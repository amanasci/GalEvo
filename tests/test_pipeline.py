import json
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pytest
from astropy.io import fits

from galaxy_evolution.dataset import GalaxyDataset
from galaxy_evolution.download import Store
from galaxy_evolution.io import rows
from galaxy_evolution.merger_trees import read_mpb
from galaxy_evolution.metadata import H, MASS_FACTOR, physical, time_metadata
from galaxy_evolution.pipeline import read_config, run_collection
from galaxy_evolution.preprocess import BANDS, inspect_fits, legacy_rgb, rebin_flux
from galaxy_evolution.report import write_report
from galaxy_evolution.sampling import sample, splits
from galaxy_evolution.tng_client import ORIGIN, SourceError, TNGClient, image_url, official_url
from galaxy_evolution.validate import validate

SIM = "TNG50-1"
TID = "TNG50-1:91:1"
ROOT = f"{ORIGIN}/api/{SIM}"


class Response:
    def __init__(self, data):
        self.data = data
        self.headers = {"Content-Length": str(len(data))}

    def iter_content(self, chunk_size):
        for start in range(0, len(self.data), chunk_size):
            yield self.data[start:start + chunk_size]


class FixtureClient:
    def __init__(self, responses):
        self.responses = responses
        self.calls = Counter()

    def get(self, url, consume):
        self.calls[url] += 1
        if url not in self.responses:
            raise SourceError("unavailable", 404)
        return consume(Response(self.responses[url]))


def hdf(path, data):
    with h5py.File(path, "w") as file:
        for field, value in data.items():
            file[field] = value
    return path.read_bytes()


def fixture(tmp_path):
    snaps = [91, 84, 78, 72]
    ids = [1, 65, 4, 1]  # Same Subfind ID at 72 and 91 has distinct tree nodes.
    tree = {
        "SnapNum": snaps, "SubfindID": ids, "SubhaloID": [501, 502, 503, 504],
        "TreeID": [80] * 4, "FirstProgenitorID": [502, 503, 504, -1],
        "DescendantID": [111, 501, 502, 503], "MainLeafProgenitorID": [504] * 4,
        "SubhaloIDRaw": [snap * 10**12 + sf for snap, sf in zip(snaps, ids, strict=True)],
        "SubhaloMassType": [[.1, 1., 0, 0, .2, 0]] * 4,
        "SubhaloMass": [1.3] * 4, "SubhaloSFR": [0, .3, .1, 0],
        "SubhaloHalfmassRadType": [[2, 3, 0, 0, 1, 0]] * 4,
        "SubhaloStarMetallicity": [.03] * 4, "SubhaloGasMetallicity": [.01] * 4,
        "SubhaloBHMass": [.001] * 4, "SubhaloBHMdot": [.0001] * 4, "Group_M_Crit200": [5.] * 4,
        "SubhaloGrNr": [10] * 4, "SubhaloPos": [[5, 6, 7]] * 4, "SubhaloVel": [[1, 2, 3]] * 4,
        "SubhaloFlag": [True] * 4,
    }
    encoded = hdf(tmp_path / "tree.hdf5", tree)
    prefix = ROOT + "/snapshots/91/subhalos/1/sublink/"
    response = {prefix + kind + ".hdf5": encoded for kind in ("mpb", "full")}
    response[ROOT + "/files/groupcat-91/?Subhalo=SubhaloMassType"] = hdf(
        tmp_path / "mass.hdf5", {"SubhaloMassType": [[0, 0, 0, 0, .01, 0], tree["SubhaloMassType"][0]]})
    response[ROOT + "/files/groupcat-91/?Subhalo=SubhaloFlag"] = hdf(
        tmp_path / "flag.hdf5", {"SubhaloFlag": [1, 1]})
    response[f"{ROOT}/snapshots/"] = json.dumps([
        {"number": snap, "redshift": np.interp(snap, [72, 78, 84, 91], [.4, .3, .2, .1])}
        for snap in range(72, 92)
    ]).encode()
    inventory = []
    bands = sorted(BANDS["idealized"])
    for i, (snap, subfind) in enumerate(zip(snaps, ids, strict=True)):
        response[f"{ROOT}/snapshots/{snap}/halos/10/info.json"] = json.dumps(
            {"GroupFirstSub": subfind if snap != 78 else 88, "GroupMass": 6., "Group_M_Crit200": 5.}).encode()
        response[f"{ROOT}/snapshots/{snap}/subhalos/{subfind}/info.json"] = json.dumps(
            {key: value[i] for key, value in tree.items() if key.startswith("Subhalo")}).encode()
        if snap == 78:
            continue
        url = image_url(SIM, snap, subfind, "idealized", "v3")
        inventory.append(url)
        image = fits.HDUList([fits.PrimaryHDU()])
        image[0].header["SIM"] = SIM
        image[0].header["SNAP"] = snap
        image[0].header["SFID"] = subfind
        image[0].header["VIEW"] = "v3"
        image[0].header["CAMERA"] = "0,0,1"
        image[0].header["ROLL"] = 0
        yy, xx = np.indices((64, 64))
        galaxy = np.exp(-((yy - 31.5)**2 + (xx - 31.5)**2) / (12 + i)**2).astype("f4")
        for j, band in enumerate(bands):
            extension = fits.ImageHDU(galaxy * (.01 + .01 * j), name=band)
            extension.header["LABEL"] = band
            extension.header["BUNIT"] = "nanomaggies"
            image.append(extension)
        mock = tmp_path / "mock.fits"
        image.writeto(mock, overwrite=True, checksum=True)
        response[url] = mock.read_bytes()
    first_page = ROOT + "/files/skirt_images_hsc/"
    second = first_page + "?offset=2"
    response[first_page] = json.dumps({"results": inventory[:2], "next": second}).encode()
    response[second] = json.dumps({"results": inventory[2:], "next": None}).encode()
    mapping = {"idealized": {
        "fixture_only_allow_dimensions": True,
        "bands": {name: {"hdu": name.upper(), "label_key": "LABEL", "label": name} for name in bands},
        "identity_headers": {"simulation": "SIM", "snapshot": "SNAP", "subfind": "SFID", "view": "VIEW"},
        "primary_headers": {"camera_direction": "CAMERA", "camera_roll": "ROLL"},
    }}
    return response, mapping


def test_smoke_two_passes(tmp_path):
    response, mapping = fixture(tmp_path)
    root = tmp_path / "fixture-data"
    config = read_config(Path(__file__).parents[1] / "configs" / "smoke.yaml")
    config.update(physical_fov_kpc=4, fixture_data=True)
    config["rgb"]["size"] = 32
    store = FixtureClient(response)
    run = run_collection(root, config, store, "build", mapping)
    assert len(store.calls) == len(response)
    first = {path.name: path.read_bytes() for path in run.glob("*.parquet")}
    first_calls = store.calls.copy()
    assert json.loads((run / "transfer.json").read_text())["bytes_this_invocation"] > 0
    run_collection(root, config, store, "build", mapping)
    assert first == {path.name: path.read_bytes() for path in run.glob("*.parquet")}
    assert first_calls == store.calls
    assert json.loads((run / "transfer.json").read_text())["bytes_this_invocation"] == 0
    data = GalaxyDataset(root, "smoke")
    sequence = data.get_trajectory(TID)
    assert sequence["snapshots"] == [72, 78, 84, 91]
    assert sequence["image_available_mask"] == [True, False, True, True]
    assert sequence["history"][0]["ssfr_yr_inv"] == 0
    assert sequence["history"][1]["is_central"] is False
    assert data.get_image(TID, 78) is None
    assert data.get_image(TID, 84, band="hsc_g").shape == (64, 64)
    assert data.get_image(TID, 84, representation="controlled", band="hsc_g").shape == (40, 40)
    assert data.get_image(TID, 84, representation="rgb").shape == (32, 32, 3)
    qc = validate(root, run)
    assert qc["errors"] == []
    assert any("Incomplete tree" in msg for msg in qc["warnings"])
    report = write_report(root, run, previews=True)
    assert report["complete_requested_products"] == 0
    assert report["retrieved_mpb"] == 1 and report["unique_galaxy_snapshots"] == 4
    assert report["band_view_counts"]["idealized/v3/hsc_g"] == 3
    assert len(list((run / "quality_control").glob("*.png"))) == 3


def test_tree_rejects_wrong_ids_and_broken_links(tmp_path):
    fixture(tmp_path)
    path = tmp_path / "tree.hdf5"
    assert [row["SubfindID"] for row in read_mpb(path, 91, 1)] == [1, 4, 65, 1]
    with pytest.raises(ValueError, match="anchor"):
        read_mpb(path, 91, 501)
    with h5py.File(path, "r+") as file:
        file["FirstProgenitorID"][0] = 504
    with pytest.raises(ValueError, match="Nonreciprocal"):
        read_mpb(path, 91, 1)


def test_units_and_zero_sfr():
    node = {"SubfindID": 2, "SubhaloMassType": [1, 1, 0, 0, 2, 0],
            "SubhaloSFR": 0, "SubhaloHalfmassRadType": [2, 0, 0, 0, 4, 0],
            "SubhaloBHMdot": .978, "SubhaloPos": [H, H, H], "SubhaloVel": [1., 2., 3.]}
    physical_row = physical(node, 84, .2)
    assert physical_row["stellar_mass_msun"] == 2 * MASS_FACTOR
    assert physical_row["stellar_halfmass_kpc"] == pytest.approx(4 / (1.2 * H))
    assert physical_row["bh_accretion_msun_yr"] == 10
    assert physical_row["position_comoving_kpc"] == [1., 1., 1.]
    assert physical_row["velocity_km_s"] == [1., 2., 3.]
    assert physical_row["ssfr_yr_inv"] == 0
    assert time_metadata(72, .4)["cosmic_time_gyr"] < time_metadata(91, .1)["cosmic_time_gyr"]


def test_bad_fits_and_sticky_unavailability(tmp_path):
    response, _ = fixture(tmp_path)
    url, data = next((url, data) for url, data in response.items() if url.endswith(".fits"))
    store = Store(tmp_path, FixtureClient({url: data[:-2000]}), 10**8, 0)
    assert store.fetch(url, "raw/corrupt.fits", inspect_fits)["status"] == "invalid_payload"
    assert not (tmp_path / "raw/corrupt.fits").exists()
    empty = Store(tmp_path, FixtureClient({}), 10**8, 0)
    assert empty.fetch(url, "raw/absent.fits")["status"] == "unavailable"
    assert empty.fetch(url, "raw/absent.fits")["status"] == "unavailable"
    assert empty.client.calls[url] == 1
    empty.fetch(url, "raw/absent.fits", retry_missing=True)
    assert empty.client.calls[url] == 2


def test_flux_rebin_and_channel_order():
    original = np.arange(64, dtype=float).reshape(8, 8)
    smaller, footprint = rebin_flux(original, 4, 2)
    assert footprint.min() == 1
    assert original.sum() == smaller.sum()
    _, footprint = rebin_flux(original, 8, 2)
    assert footprint[0, 0] == 0
    zero = np.zeros_like(original)
    rgb = legacy_rgb((zero, zero, np.ones_like(original)))
    assert np.all(rgb[..., 2] > rgb[..., 0])


def test_candidate_order_and_splits():
    inv = {(SIM, 91, i, "idealized", "v3"): "" for i in range(10)}
    first = sample(SIM, [.5] * 10, [1] * 10, inv, {("idealized", "v3")}, 4, 42)
    assert first == sample(SIM, [.5] * 10, [1] * 10, dict(reversed(list(inv.items()))),
                           {("idealized", "v3")}, 4, 42)
    histories = [dict(trajectory_id=tid, simulation=SIM, snapshot=84, subfind=subfind,
                      TreeID=tree) for tid, tree, subfind in (("a", 7, 9), ("b", 7, 10), ("c", 6, 10))]
    assert len({r["split"] for r in splits(histories, 42)}) == 1


def test_missing_key_and_unsafe_urls(monkeypatch):
    monkeypatch.delenv("TNG_API_KEY", raising=False)
    with pytest.raises(SourceError, match="missing_api_key"):
        TNGClient()
    for target in ("https://www.tng-project.org.evil.example/api/", ROOT + "?api_key=bad",
                   "https://www.tng-project.org/data/"):
        with pytest.raises(SourceError, match="untrusted_source_url"):
            official_url(target)


def test_live_inventory_partition_shape(tmp_path):
    from galaxy_evolution.discover_images import load_inventory

    index = f"{ROOT}/files/skirt_images_hsc/"
    urls = [f"{ROOT}/files/skirt_images_hsc_idealized_v3_{snap}/" for snap in range(72, 92)]
    ignored = f"{ROOT}/files/skirt_images_hsc_realistic_v0_91/"
    responses = {index: json.dumps([ignored, *urls]).encode()}
    for snap, url in zip(range(72, 92), urls, strict=True):
        image = image_url(SIM, snap, snap + 100, "idealized", "v3")
        responses[url] = json.dumps({"files": [image.replace("https://", "http://")]}).encode()
    client = FixtureClient(responses)
    store = Store(tmp_path, client, 10**8, 0)
    result = load_inventory(store, SIM, {("idealized", "v3")})
    assert len(result) == 20 and ignored not in client.calls
    assert result[SIM, 84, 184, "idealized", "v3"].startswith("https://")


def test_signed_redirect_keeps_api_key_on_api_host(monkeypatch):
    from galaxy_evolution.tng_client import redirect_url

    origin = ROOT + "/files/groupcat-91/"
    download = "https://data-eu.tng-project.org/file/groupcat/test/?token=fixture"
    assert redirect_url(download, origin) == (download, False)
    for rejected in (download.replace("https://", "http://"),
                     download.replace("data-eu.tng-project.org", "other.tng-project.org"),
                     download.replace("?token=", "?api_key=")):
        with pytest.raises(SourceError):
            redirect_url(rejected, origin)
    monkeypatch.setenv("TNG_API_KEY", "fixture-only")
    client = TNGClient(interval=0)
    captured = []

    class FakeResponse:
        def __init__(self, status, headers):
            self.status_code = status
            self.headers = headers

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return None

    class Session:
        def get(self, url, headers, **kwargs):
            captured.append((url, headers))
            return FakeResponse(302, {"Location": download}) if url == origin else FakeResponse(200, {})

    monkeypatch.setattr(client, "_session", lambda api: Session())
    assert client.get(origin, lambda response: response.status_code) == 200
    assert captured[0][1]["api-key"] == "fixture-only"
    assert "api-key" not in captured[1][1]


def test_ab_surface_brightness_and_wcs_recentering():
    from galaxy_evolution.preprocess import _nanomaggies

    surface_brightness = np.array([[22.5, 25.0, 99.0]])
    inferred = _nanomaggies(surface_brightness, "AB mag/arcsec2", 0.2, 99.0)
    assert inferred == pytest.approx(np.array([[0.04, 0.004, 0.0]]))
    image = np.zeros((6, 6))
    image[2, 2] = 1
    recentered, coverage = rebin_flux(image, 3, 1, (3., 3.))
    assert recentered[1, 1] == 1
    assert recentered.sum() == 1
    assert coverage.min() == 1


def test_concurrent_download_deduplicates_and_repairs_cache(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    url = ROOT + "/files/example/"
    payload = b"verified payload"
    client = FixtureClient({url: payload})
    store = Store(tmp_path, client, 10**6, 0)
    with ThreadPoolExecutor(max_workers=2) as pool:
        records = list(pool.map(lambda _: store.fetch(url, "raw/example"), range(2)))
    assert client.calls[url] == 1
    assert records[0] == records[1]
    (tmp_path / "raw/example").write_bytes(b"corrupted cache!")
    repaired = store.fetch(url, "raw/example")
    assert repaired["status"] == "verified" and repaired["sha256"] == records[0]["sha256"]
    assert (tmp_path / "raw/example").read_bytes() == payload
    assert client.calls[url] == 2
