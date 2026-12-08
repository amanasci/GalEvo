import hashlib
import json
import warnings

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.utils.exceptions import AstropyWarning
from scipy.sparse import csr_matrix

from .io import atomic
from .metadata import COSMOLOGY

BANDS = {"idealized": {"hsc_g", "hsc_r", "hsc_i", "hsc_z", "hsc_y", "clauds_u", "megacam_r"},
         "realistic": {"hsc_g", "hsc_r", "hsc_i", "hsc_z", "hsc_y"}}
RGB_BANDS = ("hsc_z", "hsc_r", "hsc_g")


def inspect_fits(path):
    with warnings.catch_warnings():
        warnings.simplefilter("error", AstropyWarning)
        return _inspect_file(path)


def _inspect_file(path):
    with fits.open(path, memmap=False, lazy_load_hdus=False) as hdus:
        hdus.verify("exception")
        if not any(hdu.is_image and hdu.header.get("NAXIS", 0) >= 2 for hdu in hdus):
            raise ValueError("FITS contains no image arrays")
        result = []
        for index, hdu in enumerate(hdus):
            if ("CHECKSUM" in hdu.header and hdu.verify_checksum() != 1
                    or "DATASUM" in hdu.header and hdu.verify_datasum() != 1):
                raise ValueError("FITS checksum mismatch")
            result.append(dict(index=index, name=hdu.name, header=hdu.header.tostring(sep="\n")))
        last = hdus.fileinfo(len(hdus) - 1)
        if path.stat().st_size < last["datLoc"] + last["datSpan"] or path.stat().st_size % 2880:
            raise ValueError("Truncated FITS block")
        return result


def extract(path, product, mapping, expected, redshift=None):
    """A release-specific mapping must be set after inspecting original headers."""
    spec = mapping[product]
    bands = spec["bands"].copy()
    if not BANDS[product] <= bands.keys():
        raise ValueError("FITS mapping omits documented filters")
    headers = inspect_fits(path)
    selected = {}
    details = {}
    primary = {}

    with fits.open(path, memmap=False) as hdus:
        for field, key in spec.get("identity_headers", {}).items():
            actual = hdus[0].header[key]
            if str(actual).casefold() != str(expected[field]).casefold():
                raise ValueError(f"FITS identity mismatch for {field}")
        for field, key in spec.get("primary_headers", {}).items():
            primary[field] = hdus[0].header.get(key)
        for field in ("physical_kpc_per_pixel", "arcsec_per_pixel", "redshift", "camera_roll",
                      "camera_inclination", "camera_azimuth"):
            if primary.get(field) is not None:
                primary[field] = float(primary[field])
        if primary.get("redshift") is not None and redshift is not None:
            if abs(float(primary["redshift"]) - redshift) > 5e-4:
                raise ValueError("FITS redshift disagrees with snapshot")
        if primary.get("camera_inclination") is not None and primary.get("camera_azimuth") is not None:
            theta, phi = np.deg2rad([primary["camera_inclination"], primary["camera_azimuth"]])
            direction = np.asarray([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])
            primary["camera_direction"] = ",".join(f"{component:.12g}" for component in direction)
        if spec.get("physical_wcs"):
            original = hdus[0].header
            wcs_keys = ("CDELT1", "CDELT2", "CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2", "CTYPE1", "CTYPE2")
            wcs = {key: original[key] for key in wcs_keys}
            if (not np.isclose(wcs["CDELT1"], wcs["CDELT2"])
                    or not (wcs["CRVAL1"] == wcs["CRVAL2"] == 0)
                    or not (wcs["CTYPE1"] == wcs["CTYPE2"] == "kpc")):
                raise ValueError("Unexpected physical WCS geometry")
            primary["reference_pixel_xy"] = [float(wcs["CRPIX1"]), float(wcs["CRPIX2"])]
            for hdu in hdus:
                if hdu.header.get("NAXIS", 0) == 2 and "FILTER" in hdu.header:
                    if any(hdu.header.get(key) != value for key, value in wcs.items()):
                        raise ValueError("Photometric WCS differs within FITS")
        for hdu in hdus:
            name = spec.get("extra_filters", {}).get(hdu.name)
            if name and name not in bands:
                bands[name] = {"hdu": hdu.name, "label_key": "FILTER", "label": hdu.header["FILTER"]}
        finite = 0
        indices = []
        shape = None
        for name, selection in bands.items():
            hdu = hdus[selection["hdu"]]
            index = selection.get("plane")
            locator = (hdus.index_of(selection["hdu"]), index)
            if locator in indices:
                raise ValueError("Duplicate FITS band selector")
            indices.append(locator)
            label_key = selection.get("label_key")
            if label_key and hdu.header[label_key] != selection["label"]:
                raise ValueError(f"FITS band label mismatch for {name}")
            if index is not None and (not isinstance(index, int) or index < 0):
                raise ValueError("FITS plane index must be a nonnegative integer")
            values = hdu.data if index is None else hdu.data[index]
            if (values is None or values.ndim != 2 or values.dtype.kind != "f"
                    or any(length < 1 for length in values.shape)):
                raise ValueError(f"Invalid FITS plane for {name}")
            if shape is not None and values.shape != shape:
                raise ValueError("Band shapes disagree")
            shape = values.shape
            invalid = int(values.size - np.count_nonzero(np.isfinite(values)))
            finite += invalid
            selected[name] = values
            details[name] = dict(
                hdu=locator[0], plane=index, unit=hdu.header.get("BUNIT", hdus[0].header.get("BUNIT")),
                zeropoint=hdu.header.get(spec.get("zeropoint_key", "MAGZP")),
                pivot_wavelength_source=hdu.header.get("WLPIVOT"),
                filter=hdu.header.get("FILTER"), nonfinite=invalid,
            )
        psf_hdus = [hdus.index_of(item) for item in spec.get("psf_hdus", [])]
    physical_scale = primary.get("physical_kpc_per_pixel")
    angular_scale = primary.get("arcsec_per_pixel")
    if product == "idealized":
        if physical_scale is not None and not np.isclose(float(physical_scale), .1, atol=.001):
            raise ValueError("FITS pixel scale disagrees with official idealized scale")
        physical_scale = float(physical_scale) if physical_scale is not None else .1
        if any(length < 499 or length > 5001 for length in shape):
            if not spec.get("fixture_only_allow_dimensions", False):
                raise ValueError("Idealized dimensions outside documented physical FoV")
    elif angular_scale is None:
        # Public specifications and publication disagree by 0.001 arcsec.
        angular_scale = None
    if angular_scale is None and physical_scale is not None and redshift is not None:
        angular_scale = float(physical_scale / COSMOLOGY.kpc_proper_per_arcmin(redshift).value * 60)
    if physical_scale is None and angular_scale is not None and redshift is not None:
        physical_scale = float(angular_scale * COSMOLOGY.kpc_proper_per_arcmin(redshift).value / 60)
    if primary.get("camera_direction") and expected["view"] == "v3":
        direction = np.asarray([float(x) for x in str(primary["camera_direction"]).split(",")])
        if direction.shape != (3,) or not np.allclose(np.abs(direction), [0, 0, 1], atol=1e-5):
            raise ValueError("v3 direction disagrees with the documented box z axis")
    meta = dict(bands=details, shape=list(shape), nonfinite=finite, dimensions_verified=True,
                physical_kpc_per_pixel=physical_scale, arcsec_per_pixel=angular_scale,
                field_of_view_kpc=[n * physical_scale for n in shape] if physical_scale else None,
                psf_hdus=psf_hdus, headers=headers, primary=primary,
                magnitude_zero_marker=spec.get("magnitude_zero_marker"),
                documented_direction="box_z_axis" if expected["view"] == "v3" else None)
    return selected, meta


def save_arrays(path, arrays):
    def write(temp):
        with temp.open("wb") as stream:
            np.savez_compressed(stream, **arrays)

    atomic(path, write)


def _overlap(src_count, dst_count, ratio, offset=0):
    """Pixel overlap in native pixel units, centred on the source image."""
    bounds = (np.arange(dst_count + 1) - dst_count / 2) * ratio + src_count / 2 + offset
    ix, iy, area = [], [], []
    for i, (start, end) in enumerate(zip(bounds[:-1], bounds[1:])):
        start = max(start, 0)
        end = min(end, src_count)
        for j in range(int(np.floor(start)), int(np.ceil(end))):
            overlap = min(end, j + 1) - max(start, j)
            if overlap > 0:
                ix.append(i)
                iy.append(j)
                area.append(overlap)
    return csr_matrix((area, (ix, iy)), shape=(dst_count, src_count))


def rebin_flux(image, size, ratio, reference_pixel_xy=None):
    if size < 1 or not np.isfinite(ratio) or ratio <= 0:
        raise ValueError("Invalid output image geometry")
    offset_x, offset_y = 0.0, 0.0
    if reference_pixel_xy is not None:
        ref_x, ref_y = reference_pixel_xy
        offset_x = ref_x - .5 - image.shape[1] / 2
        offset_y = ref_y - .5 - image.shape[0] / 2
    y = _overlap(image.shape[0], size, ratio, offset_y)
    x = _overlap(image.shape[1], size, ratio, offset_x)
    data = (x @ (y @ image).T).T
    coverage = np.outer(np.asarray(y.sum(axis=1)).ravel(), np.asarray(x.sum(axis=1)).ravel())
    return data, coverage / ratio**2


def _nanomaggies(image, unit, angular, zero_marker=None):
    key = str(unit).lower().replace(" ", "")
    if key in {"nanomaggies", "nanomaggy", "nmgy", "nmgy/pixel", "nanomaggies/pixel"}:
        return image.astype(np.float64, copy=False)
    if key in {"abmag/arcsec2", "abmag/arcsec^2", "abmag/arcsec**2"}:
        linear = np.power(10.0, (22.5 - image.astype(np.float64, copy=False)) / 2.5) * angular**2
        if zero_marker is not None:
            linear[image == zero_marker] = 0.0
        return linear
    if key in {"jy", "jy/pixel", "jy/pix"}:
        return image * (1e9 / 3631)
    if key == "mjy/sr" and str(unit).strip().startswith("M"):
        solid_angle = (angular * u.arcsec).to_value(u.rad) ** 2
        return image * (1e15 * solid_angle / 3631)
    if key == "jy/sr":
        solid_angle = (angular * u.arcsec).to_value(u.rad) ** 2
        return image * (1e9 * solid_angle / 3631)
    raise ValueError("Unsupported or unknown FITS flux unit for RGB")


def legacy_rgb(planes, scales=(2.2, 3.4, 6.0), offset=.03, stretch=20):
    values = np.stack(planes, axis=-1) * scales + offset
    intensity = np.maximum(values, 0).mean(axis=-1)
    factor = np.divide(np.arcsinh(stretch * intensity), np.sqrt(stretch) * intensity,
                       where=intensity > 0, out=np.zeros_like(intensity))
    return (np.clip(values * factor[..., None], 0, 1) * 255).astype(np.uint8)


def controlled(arrays, meta, fov_kpc, target_scale=.1):
    native_scale = meta["physical_kpc_per_pixel"]
    angular = meta["arcsec_per_pixel"]
    if not native_scale or not angular or meta["nonfinite"]:
        raise ValueError("Missing physical or angular scale or nonfinite pixels")
    pixels = int(round(fov_kpc / target_scale))
    if pixels < 1 or not np.isclose(pixels * target_scale, fov_kpc):
        raise ValueError("Physical FoV must be an integer number of output pixels")
    bands = {}
    for band, image in arrays.items():
        flux = _nanomaggies(image, meta["bands"][band]["unit"], angular, meta["magnitude_zero_marker"])
        data, coverage = rebin_flux(flux, pixels, target_scale / native_scale,
                                    meta["primary"].get("reference_pixel_xy"))
        if not np.allclose(coverage, 1, rtol=0, atol=1e-8):
            raise ValueError("Requested physical FoV extends outside native image")
        bands[band] = data
    return bands


def model_image(arrays, meta, settings):
    angular = meta["arcsec_per_pixel"]
    if not angular or meta["nonfinite"]:
        raise ValueError("Missing angular scale or nonfinite pixels")
    ratio = settings["arcsec_per_pixel"] / angular
    size = settings["size"]
    if size % settings["patch_size"]:
        raise ValueError("Output size must be a multiple of patch size")
    data = []
    for band in RGB_BANDS:
        converted = _nanomaggies(arrays[band], meta["bands"][band]["unit"], angular,
                                 meta["magnitude_zero_marker"])
        rebinned, coverage = rebin_flux(converted, size, ratio, meta["primary"].get("reference_pixel_xy"))
        data.append(rebinned)
    rgb = legacy_rgb(data, settings["scales"], settings["offset"], settings["stretch"])
    # JPEG sky footprints cannot be inferred. Missing simulated coverage is explicit.
    return rgb, coverage


def signature(config):
    return hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest()[:16]
