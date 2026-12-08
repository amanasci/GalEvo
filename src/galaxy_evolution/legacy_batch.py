"""Render an existing TNG image manifest with a portable Legacy calibration."""
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from PIL import Image, JpegImagePlugin
import pyarrow as pa

from .download import collection_lock
from .io import atomic, rows, sha256, table, write_json
from .legacy_render import (
    BANDS,
    JPEG_QUALITY,
    JPEG_SUBSAMPLING,
    PIXEL_ARCSEC,
    SIZE,
    render_image,
)
from .preprocess import save_arrays
from .schema import HISTORY

PROFILE = "dr8-south-hsc-grz"
PROFILE_VERSION = 1
PHYSICAL_FIELDS = (
    "redshift", "cosmic_time_gyr", "stellar_mass_msun", "gas_mass_msun",
    "dm_mass_msun", "bound_mass_msun", "halo_m200c_msun", "sfr_msun_yr",
    "ssfr_yr_inv", "stellar_halfmass_kpc", "stellar_metal_fraction",
    "gas_metal_fraction", "is_central", "fof_id", "subhalo_quality_flag",
)
RENDER_FIELDS = (
    "render_id", "source_science_sha256", "sky_tile_id", "jpeg_path",
    "jpeg_sha256", "flux_path", "flux_sha256", "coverage_path", "coverage_sha256",
    "coverage_mean", "coverage_center_mean",
)
TEXT_FIELDS = (
    "simulation", "trajectory_id", "view", "product", "status", "reason",
    "profile", "source_photometry", "observation_profile", "calibration_id",
    "config_id", "noise_mode", "source_url", "source_fits_sha256", "source_science_path",
    *RENDER_FIELDS[:-2],
)
SCHEMA = pa.schema(
    [(name, pa.string()) for name in TEXT_FIELDS]
    + [(name, pa.int64()) for name in ("snapshot", "subfind", "descendant_snapshot", "descendant_subfind", "tree_id")]
    + [HISTORY.field(name) for name in PHYSICAL_FIELDS]
    + [(name, pa.float64()) for name in RENDER_FIELDS[-2:]]
)
PRODUCTS = ("jpeg", "flux", "coverage")


def _digest(item):
    return hashlib.sha256(json.dumps(item, sort_keys=True).encode()).hexdigest()


def _under_root(root, relative):
    path = (root / relative).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Manifest path is outside the data root")
    return path


def _source_id(image):
    return tuple(image[key] for key in ("simulation", "snapshot", "subfind", "view", "product"))


def _physical_key(row):
    return tuple(row[field] for field in ("simulation", "trajectory_id", "snapshot", "subfind"))


def _calibration(path):
    header = json.loads((path / "calibration.json").read_text())
    archive = path / "calibration.npz"
    archive_hash = sha256(archive)
    if header["npz_sha256"] != archive_hash:
        raise ValueError("Calibration NPZ checksum differs from its manifest")
    if abs(float(header["pixel_arcsec"]) - PIXEL_ARCSEC) > 1e-8 or header["tile_size"] != SIZE:
        raise ValueError("Calibration scale or tile size is incompatible with the render profile")
    ids = tuple(str(tile["tile_id"]) for tile in header["tiles"])
    if not ids or len(set(ids)) != len(ids):
        raise ValueError("Calibration needs unique sky tile IDs")
    with np.load(archive, allow_pickle=False) as loaded:
        psfs = {band: loaded[f"psf_{band}"] for band in BANDS}
        sky = {band: loaded[f"noise_{band}"] for band in BANDS}
    for band in BANDS:
        if sky[band].shape != (len(ids), SIZE, SIZE) or not np.isfinite(sky[band]).all():
            raise ValueError(f"Malformed calibration sky bank for {band}")
    return header["calibration_id"], archive_hash, ids, psfs, sky


def _tile_index(image, config, length):
    if config["noise_mode"] == "paired":
        key = (image["simulation"], image["trajectory_id"], image["view"], image["product"])
    else:
        key = _source_id(image)
    return int(_digest([config, key]), 16) % length


def _reusable(root, receipt, render_id):
    if not receipt.exists():
        return None
    try:
        cached = json.loads(receipt.read_text())
        if cached.get("render_id") != render_id:
            return None
        for name in PRODUCTS:
            path = _under_root(root, cached[f"{name}_path"])
            if not path.is_file() or sha256(path) != cached[f"{name}_sha256"]:
                return None
    except (OSError, ValueError, TypeError, AttributeError, KeyError):
        return None
    return cached


def _render_one(root, directory, image, config, ids, psfs, sky):
    native = image.get("scientific_path")
    if not native or not _under_root(root, native).is_file():
        return {"status": "missing", "reason": "science_array_missing"}, False
    source = _under_root(root, native)
    source_hash = sha256(source)
    tile = _tile_index(image, config, len(ids))
    render_id = _digest([config, _source_id(image), source_hash, image["image_metadata"], ids[tile]])
    item = directory / "stamps" / render_id
    receipt = item.with_suffix(".json")
    prior = _reusable(root, receipt, render_id)
    if prior is not None:
        return prior, True

    try:
        with np.load(source, allow_pickle=False) as files:
            arrays = {f"hsc_{band}": files[f"hsc_{band}"] for band in BANDS}
        rendered = render_image(arrays, json.loads(image["image_metadata"]), psfs,
                                {band: sky[band][tile] for band in BANDS})
    except (OSError, ValueError, KeyError, TypeError) as error:
        return {"status": "error", "reason": str(error)}, False

    paths = dict(jpeg=item.with_suffix(".jpg"), flux=item.with_suffix(".flux.npz"),
                 coverage=item.with_suffix(".coverage.npz"))
    atomic(paths["jpeg"], lambda path: path.write_bytes(rendered.jpeg))
    save_arrays(paths["flux"], rendered.flux)
    save_arrays(paths["coverage"], {"geometric": rendered.coverage,
                **{f"psf_{band}": rendered.psf_coverage[band] for band in BANDS}})
    lo, hi = (SIZE - 128) // 2, (SIZE + 128) // 2
    result = dict(
        status="rendered", reason=None, render_id=render_id, source_science_sha256=source_hash,
        sky_tile_id=ids[tile], coverage_mean=float(np.mean(rendered.coverage, dtype=np.float64)),
        coverage_center_mean=float(np.mean(rendered.coverage[lo:hi, lo:hi], dtype=np.float64)),
    )
    for tag, path in paths.items():
        result[f"{tag}_path"] = str(path.relative_to(root))
        result[f"{tag}_sha256"] = sha256(path)
    write_json(receipt, result)
    return result, False


def render_catalogue(root, run, calibration=None, *, seed=20261208, noise_mode="independent"):
    """Render requested idealized epochs from a cached collection and return the Parquet path."""
    if not isinstance(run, str) or not re.fullmatch(r"[A-Za-z0-9_-]+", run):
        raise ValueError("Invalid source run name")
    if noise_mode not in {"independent", "paired"}:
        raise ValueError("Noise mode must be independent or paired")
    root = Path(root).resolve()
    source_run = root / "manifests" / run
    calibration = Path(calibration) if calibration is not None else root / "legacy_calibration" / "pilot"
    cid, archive_hash, ids, psfs, sky = _calibration(calibration)
    config = dict(
        profile=PROFILE, profile_version=PROFILE_VERSION, source_photometry="hsc_grz",
        observation_profile="legacy_dr8_south", calibration_id=cid, calibration_sha256=archive_hash,
        seed=int(seed), noise_mode=noise_mode, pixel_arcsec=PIXEL_ARCSEC, size=SIZE,
        rgb_order=["z", "r", "g"], jpeg_quality=JPEG_QUALITY, jpeg_subsampling=JPEG_SUBSAMPLING,
        orientation="jpeg_top_first", flux_unit="nanomaggies/pixel",
    )
    config_id = _digest(config)[:16]
    directory = source_run / "renders" / PROFILE / config_id
    metadata = {_physical_key(row): row for row in rows(source_run / "history.parquet")}
    inputs = [row for row in rows(source_run / "images.parquet") if row["requested"] and row["product"] == "idealized"]
    if not inputs:
        raise ValueError("Source run has no requested idealized image epochs")
    inputs.sort(key=lambda row: (_source_id(row), row["trajectory_id"]))
    records, reuse = [], 0
    with collection_lock(directory):
        for image in inputs:
            key = _physical_key(image)
            if key not in metadata:
                raise ValueError(f"Image has no physical metadata: {key}")
            node = metadata[key]
            record = {name: image[name] for name in ("simulation", "trajectory_id", "snapshot", "subfind", "view", "product")}
            record.update({name: node[name] for name in (*PHYSICAL_FIELDS, "descendant_snapshot", "descendant_subfind")})
            record.update({name: config[name] for name in ("profile", "source_photometry", "observation_profile", "calibration_id", "noise_mode")})
            record.update(config_id=config_id, tree_id=node["TreeID"], source_url=image.get("source_url"),
                          source_fits_sha256=image.get("sha256"), source_science_path=image.get("scientific_path"))
            if not image["image_listed"]:
                result, cached = {"status": "missing", "reason": "not_in_image_inventory"}, False
            elif image["validation_status"] != "passed" or image["download_status"] != "verified":
                result, cached = {"status": "missing", "reason": "source_not_verified"}, False
            else:
                result, cached = _render_one(root, directory, image, config, ids, psfs, sky)
            records.append({**record, **result})
            reuse += int(cached)
        manifest = directory / "images.parquet"
        table(manifest, records, SCHEMA)
        write_json(directory / "profile.json", config)
        summary = summarize_render(root, records)
        summary["reused"] = reuse
        write_json(directory / "summary.json", summary)
    return manifest


def summarize_render(root, records):
    """Return requested, rendered, missing and error counts plus coverage and storage."""
    root = Path(root).resolve()
    good = [row for row in records if row["status"] == "rendered"]
    result = dict(requested=len(records),
                  **{status: sum(row["status"] == status for row in records) for status in ("rendered", "missing", "error")})
    for kind in PRODUCTS:
        files = {row[f"{kind}_path"] for row in good}
        result[f"{kind}_bytes"] = sum(_under_root(root, path).stat().st_size for path in files)
    if good:
        for field in ("coverage_mean", "coverage_center_mean"):
            values = [r[field] for r in good]
            result[field] = {key: float(fn(values)) for key, fn in (("min", np.min), ("median", np.median), ("max", np.max))}
    return result


def validate_render(root, manifest):
    """Check format, numeric products and artifact hashes recorded in a render manifest."""
    root = Path(root).resolve()
    manifest = Path(manifest)
    records = rows(manifest)
    errors = []
    seen = set()
    for row in records:
        key = (_physical_key(row), row["view"], row["product"])
        if key in seen:
            errors.append(f"Duplicate render row: {key}")
        seen.add(key)
        if row["status"] != "rendered":
            if row["status"] == "error":
                errors.append(f"{key}: render failed: {row['reason']}")
            elif row["status"] != "missing" or not row["reason"]:
                errors.append(f"Invalid render status: {key}")
            if any(row[f"{name}_path"] is not None for name in PRODUCTS):
                errors.append(f"Unrendered row references an output: {key}")
            continue
        try:
            for name in PRODUCTS:
                path = _under_root(root, row[f"{name}_path"])
                if not path.is_file() or sha256(path) != row[f"{name}_sha256"]:
                    raise ValueError(f"{name} checksum mismatch")
            with Image.open(_under_root(root, row["jpeg_path"])) as jpeg:
                if (jpeg.format, jpeg.mode, jpeg.size, JpegImagePlugin.get_sampling(jpeg)) != (
                        "JPEG", "RGB", (SIZE, SIZE), JPEG_SUBSAMPLING):
                    raise ValueError("Unexpected JPEG format")
                jpeg.load()
            for key_name, expected in (("flux", set(BANDS)), ("coverage", {"geometric", *(f"psf_{b}" for b in BANDS)})):
                with np.load(_under_root(root, row[f"{key_name}_path"]), allow_pickle=False) as data:
                    if set(data.files) != expected:
                        raise ValueError(f"Wrong {key_name} planes")
                    for field in data.files:
                        plane = data[field]
                        if plane.shape != (SIZE, SIZE) or plane.dtype != np.float32 or not np.isfinite(plane).all():
                            raise ValueError(f"Invalid {field} array")
                        if key_name == "coverage" and (np.any(plane < 0) or np.any(plane > 1)):
                            raise ValueError(f"Out-of-range {field} coverage")
        except (OSError, ValueError, TypeError, KeyError) as error:
            errors.append(f"{key}: {error}")
    return {"rows_checked": len(records), "errors": errors}
