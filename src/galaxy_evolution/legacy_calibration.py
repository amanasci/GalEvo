"""Build contiguous Legacy DR8 sky-noise cutouts for the 512-pixel renderer."""

import hashlib
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, shift
from scipy.spatial import cKDTree

from .io import sha256, write_json
from .preprocess import save_arrays

BANDS = "grz"
SIZE = 512
PIXEL_ARCSEC = 0.262
EDGE = 128
STRIDE = 64
PRODUCTS = {"image": "nanomaggy", "model": "nanomaggy", "invvar": "1/nanomaggy^2"}
SKY_CUTS = {
    "whitened_mad_range": [0.5, 1.6],
    "max_model_above_two_sigma": 0.04,
    "max_residual_above_five_mad_sigma": 0.003,
}


def _image(path):
    with fits.open(path) as hdus:
        return hdus[1].data, hdus[1].header


def _products(source, brick):
    used = {}
    prefix = f"legacysurvey-{brick}"
    mask_path = source / f"{prefix}-maskbits.fits.fz"
    mask, header = _image(mask_path)
    bad = mask != 0
    reference = WCS(header).celestial
    scale = np.linalg.norm(reference.pixel_scale_matrix, axis=0) * 3600
    if not np.allclose(scale, PIXEL_ARCSEC, rtol=0, atol=0.001):
        raise ValueError(f"Expected {PIXEL_ARCSEC} arcsec/pixel on {mask_path.name}")

    height, width = bad.shape
    x = [0, width - 1, 0, width - 1, (width - 1) / 2]
    y = [0, 0, height - 1, height - 1, (height - 1) / 2]
    sky = reference.pixel_to_world(x, y)
    used[mask_path.name] = sha256(mask_path)
    band_data = {}
    for band in BANDS:
        arrays = {}
        for product, unit in PRODUCTS.items():
            path = source / f"{prefix}-{product}-{band}.fits.fz"
            image, header = _image(path)
            used[path.name] = sha256(path)
            world = WCS(header).celestial.pixel_to_world(x, y)
            if (image.shape != bad.shape or header.get("BUNIT") != unit
                    or header.get("FILTER", "").split()[:1] != [band]
                    or np.any(world.separation(sky).arcsec > 0.001)):
                raise ValueError(f"Unexpected units, filter, or grid in {path.name}")
            arrays[product] = np.asarray(image, dtype=np.float32)
            bad |= ~np.isfinite(image)
        bad |= arrays["invvar"] <= 0
        band_data[band] = arrays
    return bad, reference, band_data, used


def _clean_tile(image, model, inverse, reference_sigma):
    weight = np.sqrt(inverse)
    residual = (image - model) * weight
    residual -= np.median(residual)
    mad = np.median(np.abs(residual)) * 1.4826
    lo, hi = SKY_CUTS["whitened_mad_range"]
    if (not lo < mad < hi
            or np.mean(np.abs(model * weight) > 2) > SKY_CUTS["max_model_above_two_sigma"]
            or np.mean(np.abs(residual) > 5 * mad) > SKY_CUTS["max_residual_above_five_mad_sigma"]):
        return None
    return (residual * reference_sigma).astype(np.float32, copy=False)


def _sky_tiles(bad, bands):
    """Select unmasked, nonoverlapping boxes with matching quality in all bands."""
    height, width = bad.shape
    sat = np.pad(bad, ((1, 0), (1, 0))).cumsum(0, dtype=np.int32).cumsum(1, dtype=np.int32)
    reference_sigma = {
        k: float(np.median(1 / np.sqrt(data["invvar"][~bad]))) for k, data in bands.items()
    }
    tiles = []
    cubes = []
    for y in range(EDGE, height - EDGE - SIZE + 1, STRIDE):
        for x in range(EDGE, width - EDGE - SIZE + 1, STRIDE):
            if sat[y + SIZE, x + SIZE] - sat[y, x + SIZE] - sat[y + SIZE, x] + sat[y, x]:
                continue
            if any(abs(ty - y) < SIZE and abs(tx - x) < SIZE for ty, tx in tiles):
                continue
            region = np.s_[y:y + SIZE, x:x + SIZE]
            cube = []
            for band in BANDS:
                d = bands[band]
                cutout = _clean_tile(d["image"][region], d["model"][region], d["invvar"][region],
                                     reference_sigma[band])
                if cutout is None:
                    break
                cube.append(cutout)
            if len(cube) == len(BANDS):
                tiles.append((y, x))
                cubes.append(np.stack(cube))
    if len(cubes) < 2:
        raise ValueError("Need separate clean 512-pixel sky tiles for calibration and validation")
    return tiles, np.stack(cubes), reference_sigma


def _sky_statistics(cubes):
    pixels = cubes.transpose(1, 0, 2, 3).reshape(3, -1)
    stats = {}
    for i, band in enumerate(BANDS):
        x = cubes[:, i]
        stats[band] = {
            "robust_rms_nmgy": float(np.median(np.abs(x - np.median(x))) * 1.4826),
            "mean_nmgy": float(np.mean(x, dtype=np.float64)),
            "lag1_x_correlation": float(np.corrcoef(x[:, :, 1:].ravel(), x[:, :, :-1].ravel())[0, 1]),
            "lag1_y_correlation": float(np.corrcoef(x[:, 1:, :].ravel(), x[:, :-1, :].ravel())[0, 1]),
        }
    return {
        "tile_count": len(cubes), "bands": stats,
        "cross_band_covariance_nmgy2": np.cov(pixels).tolist(),
        "cross_band_correlation": np.corrcoef(pixels).tolist(),
        "covariance_band_order": list(BANDS),
    }


def _psf_profile(array):
    """Measure the radial FWHM and enclosed flux on the coadd pixel grid."""
    center = (np.asarray(array.shape) - 1) / 2
    y, x = np.indices(array.shape) - center[:, None, None]
    outer_radius = min(array.shape) // 2
    if outer_radius < 5:
        raise ValueError("The PSF is too small to measure the coadd profile")
    r = np.linspace(0, min(7, outer_radius), 29)
    theta = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    samples = [center[0] + r[:, None] * np.sin(theta), center[1] + r[:, None] * np.cos(theta)]
    profile = map_coordinates(array, samples, order=3).mean(axis=1)
    crossing = np.flatnonzero(profile < profile[0] / 2)
    if not len(crossing) or profile[0] <= 0:
        raise ValueError("Cannot measure a half-maximum PSF width")
    i = crossing[0]
    half = np.interp(profile[0] / 2, profile[i - 1:i + 1][::-1], r[i - 1:i + 1][::-1])
    radius = np.hypot(y, x)
    return {
        "fwhm_arcsec": float(2 * PIXEL_ARCSEC * half),
        "encircled_flux_fraction": {
            str(rr): float(np.sum(array[radius <= rr]) / np.sum(array)) for rr in (2, 3, 5)
        },
        "encircled_flux_radius_unit": "pixel",
    }


def _heldout_stars(tractor, grid, data, kernels, training_bands):
    """Compare the original PSF to a stack of other isolated stars in the same brick."""
    with fits.open(tractor) as source:
        cat = source[1].data.copy()
    x, y = grid.world_to_pixel_values(cat["ra"], cat["dec"])
    positions = np.column_stack((x, y))
    isolation = cKDTree(positions).query(positions, k=2)[0][:, 1]
    common = (np.char.strip(cat["type"].astype(str)) == "PSF") & (cat["maskbits"] == 0) & (isolation > 18)
    offsets = np.arange(-15, 16)
    radius = np.hypot(offsets[:, None], offsets)
    checks = {}
    for band in BANDS:
        input_ids = training_bands[band]["star_objids"]
        flux = cat[f"flux_{band}"]
        snr = flux * np.sqrt(np.maximum(cat[f"flux_ivar_{band}"], 0))
        chosen = (common & (flux > 15) & (flux < 4000) & (snr > 40)
                  & (cat[f"fracflux_{band}"] < .04) & (cat[f"rchisq_{band}"] < 5)
                  & ~np.isin(cat["objid"], input_ids))
        ids, stamps = [], []
        d = data[band]
        height, width = d["image"].shape
        for i in np.flatnonzero(chosen):
            cx, cy = int(round(x[i])), int(round(y[i]))
            if not (16 <= cx < width - 16 and 16 <= cy < height - 16):
                continue
            region = np.s_[cy - 15:cy + 16, cx - 15:cx + 16]
            if np.any(d["invvar"][region][radius < 10] <= 0):
                continue
            star = d["image"][region].astype(np.float64)
            star -= np.median(star[radius >= 12])
            peak = np.unravel_index(np.argmax(star), star.shape)
            if np.hypot(peak[0] - 15, peak[1] - 15) > 1.5:
                continue
            star = shift(star, (cy - y[i], cx - x[i]), order=3)
            total = np.sum(star[radius <= 11])
            if not .65 < total / flux[i] < 1.35:
                continue
            ids.append(int(cat["objid"][i]))
            stamps.append(star / total)
        result = {
            "training_star_objids": input_ids, "heldout_star_objids": ids,
            "heldout_star_count": len(ids), "kernel": _psf_profile(kernels[band]), "heldout_stack": None,
        }
        if stamps:
            stacked = np.maximum(np.median(stamps, axis=0), 0)
            stacked[radius > 13] = 0
            result["heldout_stack"] = _psf_profile(stacked)
        checks[band] = result
    return checks


def build_calibration(source: Path, psf_calibration: Path, output: Path):
    """Write the local DR8 calibration bundle and return its manifest."""
    source, psf_calibration, output = Path(source), Path(psf_calibration), Path(output)
    psf_manifest = psf_calibration.with_suffix(".json")
    parent = json.loads(psf_manifest.read_text())
    brick = parent["brick"]
    if parent["pixel_arcsec"] != PIXEL_ARCSEC:
        raise ValueError("Supplied PSFs were not measured on the target DR8 coadd grid")
    with np.load(psf_calibration, allow_pickle=False) as archive:
        kernels = {k: np.asarray(archive[f"psf_{k}"], dtype=np.float32) for k in BANDS}
    for band, kernel in kernels.items():
        if (kernel.shape != (31, 31) or not np.isfinite(kernel).all()
                or np.any(kernel < 0) or not np.isclose(kernel.sum(), 1, atol=1e-6)):
            raise ValueError(f"Invalid supplied PSF for {band}")

    bad, grid, data, source_hashes = _products(source, brick)
    tractor = source / f"tractor-{brick}.fits"
    source_hashes[tractor.name] = sha256(tractor)
    if any(parent["sources"].get(path) != digest for path, digest in source_hashes.items()):
        raise ValueError("The input coadd products differ from the original PSF calibration")
    visited, cubes, input_sigma = _sky_tiles(bad, data)

    # Reserve every fifth tile for validation; this leaves different parts of the brick in both sets.
    held_out = np.arange(len(visited)) % 5 == 1

    def provenance(y, x):
        return {"tile_id": f"{brick}-y{y:04d}-x{x:04d}", "brick": brick, "y0": y, "x0": x, "size": SIZE}

    tile_ids = [provenance(y, x) for (y, x), held in zip(visited, held_out, strict=True) if not held]
    validation_ids = [provenance(y, x) for (y, x), held in zip(visited, held_out, strict=True) if held]
    manifest = {
        "schema_version": 1,
        "survey_release": "Legacy Surveys DR8 South",
        "brick": brick, "pixel_arcsec": PIXEL_ARCSEC, "tile_size": SIZE,
        "array_band_order": list(BANDS), "noise_unit": "nanomaggies/pixel",
        "source_sha256": source_hashes, "psf_input_sha256": sha256(psf_calibration),
        "psf_manifest_sha256": sha256(psf_manifest),
        "tiles": tile_ids, "held_out_tiles": validation_ids,
        "sky_selection": {"scan_stride_pixels": STRIDE, "edge_margin_pixels": EDGE,
                          "tile_cuts": SKY_CUTS, "nonoverlapping": True,
                          "mask": "all optical maskbits clear; finite data and positive inverse variance in grz"},
        "depth_recipe": "Subtract Tractor model; whiten using each pixel's inverse variance; subtract tile median; rescale each band to the brick median noise depth.",
        "reference_noise_sigma_nmgy": input_sigma,
    }
    payload = json.dumps(manifest, sort_keys=True, allow_nan=False).encode()
    manifest["calibration_id"] = f"dr8-south-{brick}-512-{hashlib.sha256(payload).hexdigest()[:16]}"
    checks = {
        "usable_sky": _sky_statistics(cubes[~held_out]),
        "heldout_sky": _sky_statistics(cubes[held_out]),
        "psf": _heldout_stars(tractor, grid, data, kernels, parent["bands"]),
    }
    output.mkdir(parents=True, exist_ok=True)
    arrays = {f"psf_{band}": kernels[band] for band in BANDS}
    arrays.update({f"noise_{band}": cubes[~held_out, i] for i, band in enumerate(BANDS)})
    save_arrays(output / "calibration.npz", arrays)
    manifest["npz_sha256"] = sha256(output / "calibration.npz")
    manifest["validation"] = checks
    write_json(output / "calibration.json", manifest)
    return manifest
