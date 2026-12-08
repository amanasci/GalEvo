"""Render idealized HSC g/r/z images onto a Legacy Survey DR8 South grid."""

from collections.abc import Mapping
from dataclasses import dataclass
from io import BytesIO

import numpy as np
from PIL import Image
from scipy.signal import fftconvolve

from .preprocess import _nanomaggies, legacy_rgb, rebin_flux

BANDS = ("g", "r", "z")
SIZE = 512
PIXEL_ARCSEC = 0.262
JPEG_QUALITY = 90
JPEG_SUBSAMPLING = 2  # 4:2:0


@dataclass(frozen=True)
class RenderedImage:
    """The JPEG and its co-registered arrays, with the top row first.

    Flux includes the convolved source plus the adopted sky in nMgy/pixel.
    Coverage is the fraction of each projected pixel supported by the native
    stamp before convolution. PSF coverage gives the band-specific fraction
    of the kernel supported by native data at each output pixel.
    """

    flux: dict[str, np.ndarray]
    jpeg: bytes
    coverage: np.ndarray
    psf_coverage: dict[str, np.ndarray]


def encode_jpeg(flux: Mapping[str, np.ndarray]) -> bytes:
    """Encode g/r/z flux arrays already in top-row-first JPEG orientation."""
    planes = [np.asarray(flux[band]) for band in ("z", "r", "g")]
    if any(plane.ndim != 2 or not np.isfinite(plane).all() for plane in planes):
        raise ValueError("JPEG input requires finite two-dimensional g/r/z planes")
    if len({plane.shape for plane in planes}) != 1:
        raise ValueError("JPEG input band shapes disagree")

    with BytesIO() as encoded:
        Image.fromarray(legacy_rgb(planes)).save(
            encoded,
            format="JPEG",
            quality=JPEG_QUALITY,
            subsampling=JPEG_SUBSAMPLING,
            optimize=False,
            progressive=False,
        )
        return encoded.getvalue()


def _kernel(value: np.ndarray, band: str) -> np.ndarray:
    kernel = np.asarray(value, dtype=np.float64)
    if (kernel.ndim != 2 or any(length % 2 == 0 for length in kernel.shape)
            or not np.isfinite(kernel).all() or np.any(kernel < 0)):
        raise ValueError(f"{band}-band PSF must be finite, nonnegative, and odd-sized in both axes")
    total = kernel.sum()
    if not np.isfinite(total) or total <= 0:
        raise ValueError(f"{band}-band PSF must have finite positive flux")
    return kernel / total


def _as_display(array: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(array[::-1], dtype=np.float32)


def render_image(
    arrays: Mapping[str, np.ndarray],
    metadata: Mapping,
    psfs: Mapping[str, np.ndarray],
    sky: Mapping[str, np.ndarray],
) -> RenderedImage:
    """Render native idealized HSC bands with band-specific PSFs and matched sky.

    `arrays` and `metadata` use the cached science product's band keys and FITS
    geometry. `psfs` and `sky` use g/r/z keys and the DR8 pixel scale. All
    spatial inputs use FITS array orientation. Convolution runs in linear flux
    on a padded target grid, using native data beyond the final crop when
    available, then the co-located residual sky is added. Outside the native
    footprint no source flux is invented. The returned arrays and final JPEG
    all use the same top-row-first orientation.
    """
    angular = metadata.get("arcsec_per_pixel")
    if angular is None or not np.isfinite(angular) or angular <= 0:
        raise ValueError("Native angular pixel scale must be finite and positive")
    reference = np.asarray(metadata.get("primary", {}).get("reference_pixel_xy"), dtype=float)
    if reference.shape != (2,) or not np.isfinite(reference).all():
        raise ValueError("Rendering requires the native FITS reference pixel")

    bands = {band: np.asarray(arrays[f"hsc_{band}"]) for band in BANDS}
    if any(value.ndim != 2 or not value.size or not np.isfinite(value).all()
           for value in bands.values()):
        raise ValueError("Native HSC g/r/z bands must be finite, nonempty, two-dimensional images")
    shape = bands["g"].shape
    if any(value.shape != shape for value in bands.values()):
        raise ValueError("Native HSC g/r/z band shapes disagree")
    if not np.all((reference >= .5) & (reference <= np.asarray(shape[::-1]) + .5)):
        raise ValueError("Native FITS reference pixel lies outside the image")

    background = {band: np.asarray(sky[band], dtype=np.float64) for band in BANDS}
    if any(value.shape != (SIZE, SIZE) or not np.isfinite(value).all()
           for value in background.values()):
        raise ValueError("Sky must contain finite 512×512 residual planes for all three bands")
    kernels = {band: _kernel(psfs[band], band) for band in BANDS}
    margin = max(max(kernel.shape) // 2 for kernel in kernels.values())
    crop = np.s_[margin:margin + SIZE, margin:margin + SIZE]
    ratio = PIXEL_ARCSEC / angular

    flux = {}
    psf_coverage = {}
    coverage = None
    for band in BANDS:
        source = _nanomaggies(
            bands[band], metadata["bands"][f"hsc_{band}"]["unit"],
            angular, metadata.get("magnitude_zero_marker"),
        )
        if not np.isfinite(source).all():
            raise ValueError(f"Nonfinite source flux after conversion in {band} band")
        projected, support = rebin_flux(source, SIZE + 2 * margin, ratio, reference)
        support = np.clip(support, 0, 1)
        if coverage is None:
            coverage = _as_display(support[crop])
            if not np.any(coverage):
                raise ValueError("Native image has no coverage on the output grid")

        kernel = kernels[band]
        convolved = fftconvolve(projected, kernel, mode="same")[crop]
        weighted = np.clip(fftconvolve(support, kernel, mode="same")[crop], 0, 1)
        # FFT roundoff outside the compact support is not faint galaxy flux.
        outside = weighted <= 1e-12
        convolved[outside] = 0
        weighted[outside] = 0
        psf_coverage[band] = _as_display(weighted)
        flux[band] = _as_display(convolved + background[band])

    return RenderedImage(flux=flux, jpeg=encode_jpeg(flux), coverage=coverage,
                         psf_coverage=psf_coverage)
