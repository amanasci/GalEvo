from io import BytesIO

import numpy as np
from PIL import Image, JpegImagePlugin
import pytest

from galaxy_evolution.legacy_render import BANDS, PIXEL_ARCSEC, SIZE, render_image


def fixture(shape, reference, unit="nMgy/pixel"):
    planes = {f"hsc_{band}": np.zeros(shape) for band in BANDS}
    metadata = {
        "arcsec_per_pixel": PIXEL_ARCSEC,
        "primary": {"reference_pixel_xy": reference},
        "bands": {f"hsc_{band}": {"unit": unit} for band in BANDS},
    }
    psfs = {band: np.ones((1, 1)) for band in BANDS}
    sky = {band: np.zeros((SIZE, SIZE)) for band in BANDS}
    return planes, metadata, psfs, sky


def test_render_converts_magnitude_and_orients_jpeg_and_flux():
    planes, meta, psfs, sky = fixture((SIZE, SIZE), (256.5, 256.5), "AB mag/arcsec2")
    meta["magnitude_zero_marker"] = 99
    for values in planes.values():
        values.fill(99)
    planes["hsc_z"][80:96, 80:96] = 20.0

    result = render_image(planes, meta, psfs, sky)
    expected = np.float32(10 * PIXEL_ARCSEC**2)
    assert result.flux["z"].dtype == np.float32
    assert result.flux["z"][SIZE - 85, 84] == pytest.approx(expected)
    assert result.flux["z"][84, 84] == pytest.approx(0, abs=1e-12)
    np.testing.assert_allclose(result.flux["z"].sum(), 16 * 16 * expected, atol=1e-5)
    np.testing.assert_array_equal(result.coverage, 1)
    np.testing.assert_array_equal(result.psf_coverage["z"], 1)

    with Image.open(BytesIO(result.jpeg)) as image:
        assert image.mode == "RGB" and image.size == (SIZE, SIZE)
        assert JpegImagePlugin.get_sampling(image) == 2
        red, green, blue = image.getpixel((86, SIZE - 87))
        assert red > green + 50 and red > blue + 50
        with BytesIO() as comparison:
            Image.new("RGB", (32, 32)).save(comparison, "JPEG", quality=90)
            comparison.seek(0)
            with Image.open(comparison) as expected_jpeg:
                assert image.quantization == expected_jpeg.quantization
    assert result.jpeg == render_image(planes, meta, psfs, sky).jpeg


def test_convolution_uses_native_source_beyond_crop_and_normalizes_psf():
    planes, meta, psfs, sky = fixture((SIZE, SIZE + 4), (258.5, 256.5))
    planes["hsc_r"][81, SIZE + 2] = 9
    psfs["r"] = np.ones((1, 3))

    result = render_image(planes, meta, psfs, sky)
    assert result.flux["r"][SIZE - 82, -1] == pytest.approx(3)
    np.testing.assert_allclose(result.flux["r"].sum(), 3, atol=1e-7)
    np.testing.assert_allclose(result.flux["r"][:, 0], 0, atol=1e-10)
    np.testing.assert_allclose(result.flux["g"], 0, atol=1e-10)
    np.testing.assert_array_equal(result.psf_coverage["r"], 1)


def test_coverage_distinguishes_native_psf_spillover_and_sky():
    planes, meta, psfs, sky = fixture((6, 6), (3.5, 2.5))
    planes["hsc_g"][0, 0] = 9
    psfs["g"] = np.ones((3, 3))
    sky["g"][0, 7] = -.125

    result = render_image(planes, meta, psfs, sky)
    assert result.coverage.sum() == pytest.approx(36)
    assert result.coverage[252, 255] == 1
    assert result.coverage[259, 255] == 0
    assert result.coverage[256, 252] == 0
    assert result.psf_coverage["g"][256, 252] > 0
    assert result.flux["g"][256, 252] == pytest.approx(1)
    assert result.psf_coverage["r"][256, 252] == 0
    assert result.psf_coverage["g"][-1, 7] == 0
    assert result.flux["g"][-1, 7] == -.125


def test_renderer_rejects_missing_wcs_and_wrong_sky_geometry():
    planes, meta, psfs, sky = fixture((6, 6), (3.5, 3.5))
    with pytest.raises(ValueError, match="reference pixel"):
        render_image(planes, {**meta, "primary": {}}, psfs, sky)
    with pytest.raises(ValueError, match="512"):
        render_image(planes, meta, psfs, {**sky, "r": np.zeros((128, 128))})
    with pytest.raises(ValueError, match="odd-sized"):
        render_image(planes, meta, {**psfs, "z": np.ones((2, 2))}, sky)
