import json
from collections import Counter, defaultdict
from math import ceil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
from pyarrow import parquet

from .dataset import GalaxyDataset
from .io import rows, write_json


def summarize(root, directory):
    def read(name):
        path = directory / f"{name}.parquet"
        return rows(path) if path.exists() else []

    config = json.loads((directory / "config.json").read_text())
    histories, images, availability = read("history"), read("images"), read("availability")
    trees = read("trees")
    split_counts = Counter(row["split"] for row in read("splits"))
    candidate_path = directory / "candidates.parquet"
    candidate_reasons = Counter()
    if candidate_path.exists():
        for batch in parquet.ParquetFile(candidate_path).iter_batches(columns=["reason"]):
            candidate_reasons.update(batch.column(0).to_pylist())
    selected_count = candidate_reasons["selected"]
    missing_properties = {field: sum(row[field] is None for row in histories)
                          for field in ("stellar_mass_msun", "gas_mass_msun", "dm_mass_msun",
                                        "bound_mass_msun", "sfr_msun_yr", "ssfr_yr_inv",
                                        "stellar_halfmass_kpc", "gas_halfmass_kpc",
                                        "stellar_metal_fraction", "gas_metal_fraction",
                                        "bh_mass_msun", "bh_accretion_msun_yr", "halo_m200c_msun",
                                        "halo_fof_mass_msun", "is_central", "fof_id",
                                        "position_comoving_kpc", "velocity_km_s", "subhalo_quality_flag")}
    requested = {(kind, view) for kind in config["products"] for view in config["views"]}
    desired = {(snap, kind, view) for snap in config["image_snapshots"] for kind, view in requested}
    by_tid = defaultdict(set)
    bands = Counter()
    for item in images:
        if item["validation_status"] == "passed":
            by_tid[item["trajectory_id"]].add((item["snapshot"], item["product"], item["view"]))
            for band in json.loads(item["image_metadata"])["bands"]:
                bands[f'{item["product"]}/{item["view"]}/{band}'] += 1

    def distributions(data):
        stats = {}
        for field in ("stellar_mass_msun", "redshift", "sfr_msun_yr", "ssfr_yr_inv"):
            selected = [r[field] for r in data if r[field] is not None]
            stats[field] = {"n": len(selected), "missing": len(data) - len(selected),
                            "zero": selected.count(0),
                            "p0_25_50_75_100": np.percentile(selected, [0, 25, 50, 75, 100]).tolist()
                            if selected else None}
        stats["central_satellite"] = dict(Counter(str(r["is_central"]) for r in data))
        return stats

    lengths = Counter(row["trajectory_id"] for row in histories)
    nodes = {(row["trajectory_id"], row["snapshot"]): row for row in histories}
    windows = defaultdict(set)
    for tid, snap in nodes:
        windows[tid].add(snap)
    sizes = [item["bytes"] for item in images if item.get("bytes") is not None]
    footprint = []
    for item in images:
        if item.get("coverage_path") and (root / item["coverage_path"]).is_file():
            with np.load(root / item["coverage_path"], allow_pickle=False) as data:
                footprint.append(data["coverage"].mean().item())
    storage_by_product = {}
    for field in ("raw_path", "scientific_path", "controlled_path", "rgb_path", "coverage_path", "layout_path"):
        paths = {item[field] for item in images if item.get(field)}
        storage_by_product[field] = sum((root / path).stat().st_size for path in paths if (root / path).is_file())
    for field in ("mpb_path", "full_path"):
        paths = {item[field] for item in trees if item.get(field)}
        storage_by_product[field] = sum((root / path).stat().st_size for path in paths if (root / path).is_file())
    per_snapshot = defaultdict(Counter)
    for row in availability:
        stats = per_snapshot[row["snapshot"]]
        stats["listed" if row["image_listed"] else "unlisted"] += 1
        if not row["image_listed"]:
            node = nodes[row["trajectory_id"], row["snapshot"]]
            for reason in node["below_catalogue_criteria"]:
                stats[reason] += 1
    root_bytes = sum(path.stat().st_size for path in root.rglob("*") if path.is_file())
    return {
        "fixture_data": bool(config.get("fixture_data")),
        "candidate_population_observed": (directory / "candidates.parquet").exists(),
        "candidates": sum(candidate_reasons.values()), "selected": selected_count,
        "split_trajectory_counts": dict(split_counts),
        "tree_attempt_status": dict(Counter(tree["mpb_status"] for tree in trees)),
        "selected_without_tree_attempt": selected_count - len(trees),
        "physical_null_counts": missing_properties,
        "candidate_reasons": dict(candidate_reasons),
        "retrieved_mpb": sum(tree["mpb_status"] == "verified" for tree in trees),
        "retrieved_full_trees": sum(tree["full_status"] == "verified" for tree in trees),
        "usable_trajectories_at_least_two_image_snapshots": sum(len({k[0] for k in v}) >= 2 for v in by_tid.values()),
        "complete_requested_products": sum(desired <= value for value in by_tid.values()),
        "twenty_snapshot_histories": sum(value == 20 for value in lengths.values()),
        "unique_galaxy_snapshots": len({(r["simulation"], r["snapshot"], r["subfind"]) for r in histories}),
        "band_view_counts": dict(bands), "download_status": dict(Counter(r["download_status"] for r in images)),
        "validation_status": dict(Counter(r["validation_status"] for r in images)),
        "rgb_status": dict(Counter(r.get("rgb_status") for r in images if r["requested"])),
        "rgb_covered_fraction_min_median_max": [min(footprint), float(np.median(footprint)), max(footprint)]
        if footprint else None,
        "controlled_status": dict(Counter(r.get("controlled_status") for r in images if r["requested"])),
        "availability_per_snapshot": dict(per_snapshot), "tree_length_histogram": dict(Counter(lengths.values())),
        "missing_tree_nodes_per_snapshot": {snap: sum(snap not in w for w in windows.values()) for snap in range(72, 92)},
        "all_physical": distributions(histories),
        "descendant_physical": distributions([r for r in histories if r["snapshot"] == 91]),
        "complete_physical": distributions([r for r in histories if desired <= by_tid.get(r["trajectory_id"], set())]),
        "raw_fits_bytes": sum(sizes), "storage_root_bytes": root_bytes,
        "referenced_product_bytes": storage_by_product,
        "fits_size_bytes_min_median_mean_max": [min(sizes), float(np.median(sizes)), float(np.mean(sizes)), max(sizes)]
        if sizes else None,
        "raw_storage_scenarios_bytes_from_measured_mean": {
            f"{n}_histories_{snaps}_snapshots_{views}_views_{p}_products": int(np.mean(sizes) * n * snaps * views * p)
            for n, snaps, views, p in ((30, 4, 1, 1), (1000, 4, 1, 1), (1000, 20, 1, 1),
                                      (5000, 20, 1, 1), (1000, 20, 4, 2))
        } if sizes else None,
    }


def make_previews(root, directory, maximum=3):
    dataset = GalaxyDataset(root, directory.name)
    output = directory / "quality_control"
    output.mkdir(exist_ok=True)
    config = json.loads((directory / "config.json").read_text())
    view, product = config["views"][0], config["products"][0]
    fixture = "Synthetic fixture · " if config.get("fixture_data") else ""
    coverage_counts = {tid: sum(dataset.get_trajectory(tid, view, product)["image_available_mask"])
                       for tid in dataset.trajectory_ids()}
    ids = sorted(coverage_counts, key=lambda tid: (-coverage_counts[tid], tid))
    selected = ids[:maximum]
    if len(ids) > maximum > 1 and coverage_counts[ids[-1]] < coverage_counts[ids[0]]:
        selected[-1] = ids[-1]
    for tid in selected:
        trajectory = dataset.get_trajectory(tid, view, product)
        history = trajectory["history"]
        requested = config["image_snapshots"]
        indexed = {row["snapshot"]: row for row in history}
        columns = min(5, len(requested))
        nrows = ceil(len(requested) / columns)
        fig, axes = plt.subplots(nrows, columns, figsize=(2.25 * columns, 3 * nrows),
                                squeeze=False, constrained_layout=True)
        physical_fig, physical_axes = plt.subplots(nrows, columns, figsize=(2.25 * columns, 3 * nrows),
                                                   squeeze=False, constrained_layout=True)
        all_images = dict(zip(trajectory["snapshots"], trajectory["images"], strict=True))
        surface_norm = LogNorm(vmin=10**((22.5 - 28) / 2.5), vmax=10**((22.5 - 18) / 2.5))
        for ax in physical_axes.flat:
            ax.set_axis_off()
        for ax in axes.flat:
            ax.set_axis_off()
        for ax, physical_ax, snap in zip(axes.flat, physical_axes.flat, requested):
            row = indexed.get(snap)
            rgb = dataset.get_image(tid, snap, view, product, representation="rgb")
            if rgb is None:
                ax.text(.5, .5, "Image unavailable", ha="center")
            else:
                ax.imshow(rgb)
            annotation = f"Snapshot {snap}"
            if row:
                mass, ssfr = row["stellar_mass_msun"], row["ssfr_yr_inv"]
                mass_text = f"{mass:.2e}" if mass is not None else "missing"
                ssfr_text = f"{ssfr:.2e}" if ssfr is not None else "missing"
                annotation += f'\nz={row["redshift"]:.3f}\nM★ {mass_text} M☉\nsSFR {ssfr_text} yr⁻¹'
            ax.set_title(annotation, fontsize=8)
            physical_ax.set_title(annotation, fontsize=8)
            flux = dataset.get_image(tid, snap, view, product, representation="controlled", band="hsc_r")
            if flux is None:
                physical_ax.text(.5, .5, "Physical aperture unavailable", ha="center", fontsize=8)
            else:
                source = json.loads(all_images[snap]["image_metadata"])
                angular = (source["arcsec_per_pixel"] * source["controlled"]["physical_kpc_per_pixel"]
                           / source["physical_kpc_per_pixel"])
                surface_brightness = np.maximum(flux / angular**2, surface_norm.vmin)
                physical_ax.imshow(surface_brightness, cmap="gray", norm=surface_norm, origin="lower")
        fig.suptitle(f"{fixture}{tid} · {view} · {product}")
        label = tid.replace(":", "_")
        fig.savefig(output / f"{label}_contact.png", dpi=130)
        plt.close(fig)
        physical_fov = config.get("physical_fov_kpc")
        aperture = f"{physical_fov:g} kpc aperture" if physical_fov else "fixed physical aperture"
        physical_fig.suptitle(f"{fixture}{tid} · {view} · HSC r · {aperture}, 18–28 AB mag/arcsec²")
        physical_fig.savefig(output / f"{label}_physical_contact.png", dpi=130)
        plt.close(physical_fig)
        fig, axes = plt.subplots(3, 1, figsize=(6, 6), sharex=True, constrained_layout=True)
        for ax, field, units in zip(axes, ("stellar_mass_msun", "sfr_msun_yr", "ssfr_yr_inv"),
                                   ("Stellar mass (M☉)", "SFR (M☉/yr)", "sSFR (1/yr)"), strict=True):
            ax.plot([r["cosmic_time_gyr"] for r in history], [r[field] for r in history], "o-")
            ax.set_ylabel(units)
        fig.suptitle(f"{fixture}{tid}")
        axes[-1].set_xlabel("Cosmic time (Gyr)")
        fig.savefig(output / f"{label}_physical.png", dpi=130)
        plt.close(fig)


def write_report(root, directory, previews=False):
    report = summarize(root, directory)
    write_json(directory / "summary.json", report)
    if previews:
        make_previews(root, directory)
    return report
