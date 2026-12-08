"""Calibrate a representative Legacy Survey DR8 coadd using its public products."""
import argparse
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import shift
from scipy.spatial import cKDTree

from galaxy_evolution.io import sha256, write_json
from galaxy_evolution.preprocess import save_arrays

BANDS = "grz"
BRICK = "1501p020"
PIXEL_ARCSEC = .262


def data_at(folder, product, band=""):
    suffix = "-" + band if band else ""
    with fits.open(folder / f"legacysurvey-{BRICK}-{product}{suffix}.fits.fz") as hdus:
        return hdus[1].data, hdus[1].header


def star_kernel(band, cat, image, ivar, wcs, fwhm):
    x, y = wcs.world_to_pixel_values(cat["ra"], cat["dec"])
    positions = np.column_stack((x, y))
    isolation = cKDTree(positions).query(positions, k=2)[0][:, 1]
    flux = cat[f"flux_{band}"]
    sn = flux * np.sqrt(np.maximum(cat[f"flux_ivar_{band}"], 0))
    choice = (np.char.strip(cat["type"].astype(str)) == "PSF") & (cat["maskbits"] == 0)
    choice &= (isolation > 18) & (flux > 40) & (flux < 4000) & (sn > 90)
    choice &= (cat[f"fracflux_{band}"] < .04) & (cat[f"rchisq_{band}"] < 5)
    offsets = np.arange(-15, 16)
    radius = np.hypot(offsets[:, None], offsets)
    stamps, stars = [], []
    for index in np.flatnonzero(choice)[np.argsort(-sn[choice])][:120]:
        cx, cy = int(round(x[index])), int(round(y[index]))
        if any(i < 16 or i >= d - 16 for i, d in zip((cy, cx), image.shape, strict=True)):
            continue
        region = np.s_[cy-15:cy+16, cx-15:cx+16]
        if np.any(ivar[region][radius < 10] <= 0):
            continue
        star = image[region].astype("f8")
        star -= np.median(star[radius >= 12])
        peak = np.unravel_index(np.argmax(star), star.shape)
        if np.hypot(peak[0] - 15, peak[1] - 15) > 1.5:
            continue
        star = shift(star, (cy - y[index], cx - x[index]), order=3)
        total = star[radius <= 11].sum()
        if not .65 < total / flux[index] < 1.35:
            continue
        stamps.append(star / total)
        stars.append(int(cat["objid"][index]))
    if len(stamps) < 8:
        raise ValueError(f"Only {len(stamps)} usable PSF stars in {band}")
    kernel = np.maximum(np.median(stamps, axis=0), 0)
    kernel[radius > 13] = 0
    kernel /= kernel.sum()
    # Compare the azimuthal half-maximum width of the empirical kernel with the map.
    radii = np.linspace(0, 7, 29)
    from scipy.ndimage import map_coordinates
    theta = np.linspace(0, 2*np.pi, 72, endpoint=False)
    profile = map_coordinates(kernel, [15 + radii[:,None]*np.sin(theta),
                                      15 + radii[:,None]*np.cos(theta)], order=3).mean(axis=1)
    half = np.flatnonzero(profile < profile[0] / 2)[0]
    measured = 2 * PIXEL_ARCSEC * np.interp(profile[0]/2, profile[half-1:half+1][::-1], radii[half-1:half+1][::-1])
    if not .65 < measured / fwhm < 1.4:
        raise ValueError(f"Empirical PSF in {band} differs from the public FWHM map: {measured} vs {fwhm}")
    return kernel, stars, measured


def calibrate(folder, output):
    with fits.open(folder / f"tractor-{BRICK}.fits") as hdus:
        cat = hdus[1].data.copy()
    mask, _ = data_at(folder, "maskbits")
    sides = range(128, 3456, 128)
    tiles = [(y, x) for y in sides for x in sides]
    common = np.ones(len(tiles), dtype=bool)
    noise, arrays, summaries = {}, {}, {}
    for band in BANDS:
        image, hdr = data_at(folder, "image", band)
        inverse, _ = data_at(folder, "invvar", band)
        psfmap, _ = data_at(folder, "psfsize", band)
        model, _ = data_at(folder, "model", band)
        wcs = WCS(hdr)
        assert np.allclose(np.linalg.norm(wcs.pixel_scale_matrix, axis=0) * 3600, PIXEL_ARCSEC, atol=.001)
        positive = np.isfinite(inverse) & (inverse > 0)
        fwhm = float(np.median(psfmap[positive & (psfmap > 0)]))
        sigma = float(np.median(1 / np.sqrt(inverse[positive])))
        kernel, stars, measured = star_kernel(band, cat, image, inverse, wcs, fwhm)
        arrays[f"psf_{band}"] = kernel
        bank = np.zeros((len(tiles), 128, 128), dtype=np.float32)
        for i, (y, x) in enumerate(tiles):
            region = np.s_[y:y+128, x:x+128]
            if not positive[region].all() or np.any(mask[region]):
                common[i] = False
                continue
            weight = np.sqrt(inverse[region])
            residual = (image[region] - model[region]) * weight
            residual -= np.median(residual)
            robust_sigma = np.median(np.abs(residual)) * 1.4826
            model_snr = np.abs(model[region] * weight)
            if (not .5 < robust_sigma < 1.6 or np.mean(model_snr > 2) > .04
                    or np.mean(np.abs(residual) > 5*robust_sigma) > .003):
                common[i] = False
                continue
            bank[i] = residual * sigma
        noise[band] = bank
        summaries[band] = dict(docs_fwhm_arcsec=fwhm, empirical_fwhm_arcsec=float(measured),
                               ivar_median_sigma_nmgy=sigma, star_objids=stars)
    if common.sum() < 15:
        raise ValueError(f"Only {common.sum()} jointly usable blank sky tiles")
    for band in BANDS:
        bank = noise[band][common]
        arrays[f"noise_{band}"] = bank
        summaries[band]["robust_noise_sigma_nmgy"] = float(np.median(np.abs(bank)) * 1.4826)
        summaries[band]["noise_lag1_correlation"] = float(np.corrcoef(
            bank[:, :, 1:].ravel(), bank[:, :, :-1].ravel())[0, 1])
    output.mkdir(parents=True, exist_ok=True)
    save_arrays(output / "dr8_calibration.npz", arrays)
    write_json(output / "dr8_calibration.json", dict(brick=BRICK, pixel_arcsec=PIXEL_ARCSEC,
               tiles=[tile for i, tile in enumerate(tiles) if common[i]], bands=summaries,
               sources={p.name: sha256(p) for p in sorted(folder.glob("*.fits*"))}))
    print({band: (len(summaries[band]["star_objids"]), round(summaries[band]["empirical_fwhm_arcsec"], 3),
                  round(summaries[band]["noise_lag1_correlation"], 3)) for band in BANDS},
          f"{common.sum()} shared blank tiles")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    calibrate(args.source, args.output)
