import numpy as np

from galaxy_evolution.legacy_calibration import BANDS, PIXEL_ARCSEC, SIZE, _psf_profile, _sky_tiles


def test_sky_tiles_use_joint_nonoverlapping_source_pixels():
    rng = np.random.default_rng(8)
    shape = (1345, 1345)
    bad = np.zeros(shape, dtype=bool)
    bad[:640, :640] = True
    bands = {}
    for index, band in enumerate(BANDS, start=1):
        image = rng.normal(0, index, shape).astype(np.float32)
        bands[band] = {
            "image": image,
            "model": np.zeros_like(image),
            "invvar": np.full_like(image, 1 / index**2),
        }

    origins, cubes, depth = _sky_tiles(bad, bands)

    occupied = bad.copy()
    assert cubes.shape == (len(origins), 3, SIZE, SIZE)
    assert cubes.dtype == np.float32
    for y, x in origins:
        assert not occupied[y:y + SIZE, x:x + SIZE].any()
        occupied[y:y + SIZE, x:x + SIZE] = True
    for index, (band, sigma) in enumerate(depth.items()):
        assert np.isclose(sigma, index + 1)
        y, x = origins[0]
        expected = bands[band]["image"][y:y + SIZE, x:x + SIZE]
        assert np.allclose(cubes[0, index], expected - np.median(expected), atol=1e-6)


def test_psf_profile_width_uses_target_survey_pixel_scale():
    yy, xx = np.indices((31, 31)) - 15
    sigma = 1.8
    kernel = np.exp(-(xx**2 + yy**2) / (2 * sigma**2))
    kernel /= kernel.sum()
    profile = _psf_profile(kernel)

    expected_fwhm = 2 * np.sqrt(2 * np.log(2)) * sigma * PIXEL_ARCSEC
    assert np.isclose(profile["fwhm_arcsec"], expected_fwhm, rtol=0.01)
    fractions = profile["encircled_flux_fraction"]
    assert 0 < fractions["2"] < fractions["3"] < fractions["5"] < 1
