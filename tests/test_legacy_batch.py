import json

import numpy as np

from galaxy_evolution.dataset import GalaxyDataset
from galaxy_evolution.io import rows, sha256, table, write_json
from galaxy_evolution.legacy_batch import render_catalogue, validate_render
from galaxy_evolution.legacy_render import BANDS, PIXEL_ARCSEC, SIZE
from galaxy_evolution.preprocess import save_arrays
from galaxy_evolution.schema import HISTORY, IMAGES


def test_cached_render_preserves_gaps_and_repairs_an_invalid_product(tmp_path):
    source = tmp_path / "manifests" / "pilot"
    calibration = tmp_path / "calibration"
    write_json(source / "config.json", {"image_snapshots": [72, 91]})
    save_arrays(calibration / "calibration.npz", {
        **{f"psf_{band}": np.ones((1, 1), dtype=np.float32) for band in BANDS},
        **{f"noise_{band}": np.zeros((1, SIZE, SIZE), dtype=np.float32) for band in BANDS},
    })
    write_json(calibration / "calibration.json", {
        "calibration_id": "fixture", "pixel_arcsec": PIXEL_ARCSEC, "tile_size": SIZE,
        "tiles": [{"tile_id": "fixture-0"}], "npz_sha256": sha256(calibration / "calibration.npz"),
    })
    save_arrays(tmp_path / "native.npz", {f"hsc_{band}": np.ones((8, 8)) for band in BANDS})
    observed = {"arcsec_per_pixel": PIXEL_ARCSEC, "primary": {"reference_pixel_xy": [4.5, 4.5]},
                "bands": {f"hsc_{band}": {"unit": "nMgy/pixel"} for band in BANDS}}

    trajectory_id = "TNG50-1:91:8"
    trajectory = {"simulation": "TNG50-1", "trajectory_id": trajectory_id}
    nodes = [dict(trajectory, snapshot=72, subfind=90), dict(trajectory, snapshot=91, subfind=8)]
    table(source / "history.parquet", [
        dict(node, descendant_snapshot=91, descendant_subfind=8, TreeID=30, metadata_flags=[],
             stellar_mass_msun=1e10, sfr_msun_yr=0.0, ssfr_yr_inv=0.0) for node in nodes
    ], HISTORY)
    image = {"requested": True, "product": "idealized", "view": "v3", "qc_flags": []}
    table(source / "images.parquet", [
        dict(nodes[0], **image, image_listed=False),
        dict(nodes[1], **image, image_listed=True, validation_status="passed", download_status="verified",
             scientific_path="native.npz", image_metadata=json.dumps(observed)),
    ], IMAGES)

    manifest = render_catalogue(tmp_path, "pilot", calibration)
    missing, present = rows(manifest)
    assert (missing["subfind"], missing["status"], missing["ssfr_yr_inv"]) == (90, "missing", 0.0)
    assert present["sky_tile_id"] == "fixture-0"
    assert validate_render(tmp_path, manifest) == {"rows_checked": 2, "errors": []}
    dataset = GalaxyDataset(tmp_path, render_manifest=manifest)
    assert dataset.get_trajectory(trajectory_id)["render_available_mask"] == [False, True]
    assert dataset.get_image(trajectory_id, 72, representation="legacy_rgb") is None
    assert dataset.get_image(trajectory_id, 91, representation="legacy_rgb").shape == (SIZE, SIZE, 3)

    manifest_hash = sha256(manifest)
    render_catalogue(tmp_path, "pilot", calibration)
    assert sha256(manifest) == manifest_hash
    assert json.loads(manifest.with_name("summary.json").read_text())["reused"] == 1
    (tmp_path / present["jpeg_path"]).write_bytes(b"broken JPEG")
    assert "jpeg checksum mismatch" in validate_render(tmp_path, manifest)["errors"][0]
    render_catalogue(tmp_path, "pilot", calibration)
    assert sha256(manifest) == manifest_hash
    assert not validate_render(tmp_path, manifest)["errors"]
