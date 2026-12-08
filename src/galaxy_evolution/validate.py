import json
from collections import defaultdict

import h5py
import numpy as np

from .discover_images import image_key
from .io import rows, sha256
from .merger_trees import read_mpb, trajectory_id
from .metadata import FIELDS, physical as convert_physical, time_metadata
from .pipeline import read_group_field
from .preprocess import BANDS, inspect_fits


def validate(root, directory, full=True):
    errors, warnings = [], []
    physical = rows(directory / "history.parquet")
    splits = rows(directory / "splits.parquet")
    split_by_id = {row["trajectory_id"]: row["split"] for row in splits}
    if len(splits) != len(split_by_id):
        errors.append("Duplicate trajectory in split manifest")
    needed = {"stellar_mass_msun", "sfr_msun_yr", "is_central", "fof_id"}
    key_to_row = {}
    tree_groups = defaultdict(set)
    by_tid = defaultdict(list)
    snapshot_cache = {}
    snapshot_indices = {}
    group_cache = {}
    for row in physical:
        tid, snap, sim = row["trajectory_id"], row["snapshot"], row["simulation"]
        if tid != trajectory_id(sim, row["descendant_snapshot"], row["descendant_subfind"]):
            errors.append(f"Invalid trajectory identity {tid}")
        if (tid, snap) in key_to_row:
            errors.append(f"Duplicate trajectory snapshot {tid}/{snap}")
        key_to_row[tid, snap] = row
        by_tid[tid].append(row)
        clock_path = root / "catalogues" / sim / str(snap) / "snapshot.json"
        if clock_path not in snapshot_cache:
            try:
                index_file = root / "catalogues" / sim / "snapshots.json"
                if index_file.is_file():
                    if sim not in snapshot_indices:
                        snapshot_indices[sim] = {int(row["number"]): float(row["redshift"])
                                                 for row in json.loads(index_file.read_text())}
                    snapshot_cache[clock_path] = snapshot_indices[sim][snap]
                else:
                    snapshot_cache[clock_path] = float(json.loads(clock_path.read_text())["redshift"])
            except (OSError, KeyError, ValueError):
                snapshot_cache[clock_path] = None
        source_z = snapshot_cache[clock_path]
        if source_z is None or not np.isclose(source_z, row["redshift"], rtol=1e-10, atol=0):
            errors.append(f"Missing or mismatched source redshift {tid}/{snap}")
        clock = time_metadata(snap, row["redshift"])
        if any(not np.isclose(row[field], value, rtol=1e-9) for field, value in clock.items()):
            errors.append(f"Inconsistent snapshot time {tid}/{snap}")
        missing = [field for field in sorted(needed) if row[field] is None]
        if missing:
            warnings.append(f"Missing {', '.join(missing)} at {tid}/{snap}")
        if row["audit_mismatch_fields"]:
            errors.append(f"Independent API metadata mismatch {tid}/{snap}")
        raw = {field: row[field] for field in FIELDS}
        raw["SubfindID"] = row["subfind"]
        group_path = root / "catalogues" / sim / str(snap) / "halos" / f"{row['fof_id']}.json"
        if group_path.is_file():
            group = json.loads(group_path.read_text())
        else:
            group = None
            fof = row["fof_id"]
            if fof is not None and fof >= 0:
                base = root / "catalogues" / sim / str(snap)
                names = ("GroupFirstSub", "GroupMass")
                if all((base / f"{name}.hdf5").is_file() for name in names):
                    if base not in group_cache:
                        group_cache[base] = {name: read_group_field(base / f"{name}.hdf5", name, "Group")
                                             for name in names}
                    group = {name: group_cache[base][name][fof].item() for name in names}
        expected = convert_physical(raw, snap, row["redshift"], group)
        for field, value in expected.items():
            if field in FIELDS or field in clock:
                continue
            observed = row[field]
            if value is None or observed is None or isinstance(value, bool):
                matches = value == observed
            else:
                matches = np.allclose(np.asarray(observed, dtype=float), np.asarray(value, dtype=float),
                                      rtol=1e-10, atol=0, equal_nan=True)
            if not matches:
                errors.append(f"Inconsistent derived {field} at {tid}/{snap}")
    for node in rows(directory / "lineage_nodes.parquet"):
        tid, sim = node["trajectory_id"], node["simulation"]
        if tid not in split_by_id:
            errors.append(f"No split for {tid}")
            continue
        for identity in (("tree", sim, node["TreeID"]), ("node", sim, node["snapshot"], node["subfind"])):
            tree_groups[identity].add(split_by_id[tid])
    if any(len(group) > 1 for group in tree_groups.values()):
        errors.append("Lineage crosses splits")
    seen_trees = set()
    for check in rows(directory / "trees.parquet"):
        tid = check["trajectory_id"]
        if tid in seen_trees:
            errors.append(f"Duplicate trajectory record {tid}")
        seen_trees.add(tid)
        if check["full_status"] not in {"not_requested", "verified"}:
            warnings.append(f"Missing full merger tree {tid} ({check['full_status']})")
        if check["mpb_status"] != "verified":
            warnings.append(f"Missing merger tree {tid} ({check['mpb_status']})")
            continue
        sim, snap, subfind = tid.split(":")
        try:
            branch = read_mpb(root / check["mpb_path"], int(snap), int(subfind))
            want = [(n["SnapNum"], n["SubfindID"], n["SubhaloID"]) for n in branch if 72 <= n["SnapNum"] <= 91]
            got = sorted((r["snapshot"], r["subfind"], r["SubhaloID"]) for r in by_tid[tid])
            if want != got:
                errors.append(f"History does not match SubLink nodes for {tid}")
            if check["full_status"] == "verified":
                with h5py.File(root / check["full_path"], "r") as full_tree:
                    if not {n["SubhaloID"] for n in branch} <= set(full_tree["SubhaloID"][...]):
                        errors.append(f"Full tree omits MPB nodes for {tid}")
        except (OSError, ValueError, KeyError):
            errors.append(f"Invalid retained MPB for {tid}")
        time_order = sorted(by_tid[tid], key=lambda r: r["snapshot"])
        if any(a["redshift"] <= b["redshift"] for a, b in zip(time_order, time_order[1:])):
            errors.append(f"Redshift order {tid}")
        if len(time_order) < 20:
            warnings.append(f"Incomplete tree in the snapshot window for {tid} ({len(time_order)}/20)")
    seen, checksums = set(), {}
    orientations = defaultdict(set)
    image_index = directory / "images.parquet"
    for row in rows(image_index) if image_index.exists() else []:
        tid, snap = row["trajectory_id"], row["snapshot"]
        key = row["simulation"], snap, row["subfind"], row["product"], row["view"]
        if key in seen:
            errors.append(f"Duplicate image key {key}")
        seen.add(key)
        node = key_to_row.get((tid, snap))
        if node is None or (node["simulation"], node["subfind"]) != (key[0], key[2]):
            errors.append(f"Image metadata misalignment {key}")
        if row["source_url"] and image_key(row["source_url"]) != key:
            errors.append(f"Image source identity mismatch {key}")
        if row["download_status"] != "verified":
            continue
        digest = row["sha256"]
        if digest in checksums and checksums[digest] != key:
            errors.append(f"Identical FITS checksum for different keys {key} and {checksums[digest]}")
        checksums[digest] = key
        path = root / row["raw_path"]
        if not path.is_file() or sha256(path) != digest:
            errors.append(f"Missing or corrupted raw FITS {key}")
            continue
        if full:
            try:
                inspect_fits(path)
            except (OSError, ValueError, Warning):
                errors.append(f"Failed FITS integrity {key}")
        if row["validation_status"] != "passed":
            warnings.append(f"Scientific image validation {key} ({row['validation_status']})")
            continue
        data = json.loads(row["image_metadata"])
        camera = data["primary"].get("camera_direction"), data["primary"].get("camera_roll")
        if all(value is not None for value in camera):
            orientations[key[0], key[-1]].add(camera)
        else:
            warnings.append(f"Unverified camera vector or roll {key}")
        if not BANDS[row["product"]] <= set(data["bands"]):
            errors.append(f"Missing documented photometry {key}")
        if full:
            try:
                with np.load(root / row["scientific_path"], allow_pickle=False) as arrays:
                    for band in data["bands"]:
                        array = arrays[band]
                        if list(array.shape) != data["shape"] or not np.isfinite(array).all():
                            errors.append(f"Invalid scientific array {key} {band}")
            except (OSError, ValueError, KeyError):
                errors.append(f"Failed scientific array integrity {key}")
    if any(len(values) > 1 for values in orientations.values()):
        errors.append("Camera orientation changes within simulation and view")
    return {"errors": errors, "warnings": warnings}
