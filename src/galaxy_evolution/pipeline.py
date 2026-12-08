import json
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from urllib.parse import urlencode

import h5py
import numpy as np
import yaml
from PIL import Image

from . import schema
from .discover_images import load_inventory
from .download import Store, collection_lock
from .io import atomic, table, table_batches, write_json
from .merger_trees import TREE_FIELDS, read_mpb
from .metadata import FIELDS, compare_fields, physical
from .preprocess import controlled, extract, inspect_fits, model_image, save_arrays, signature
from .sampling import plan_sample, splits
from .tng_client import ORIGIN, SIMULATIONS, SourceError, snapshot_url, subhalo_url

GIB = 2**30
WINDOW = tuple(range(72, 92))
EXECUTION_SETTINGS = {"workers", "request_interval_seconds", "transfer_gib", "disk_reserve_gib"}


def read_config(path):
    config = yaml.safe_load(Path(path).read_text())
    if config["simulation"] not in SIMULATIONS or not config["run"].replace("_", "").isalnum():
        raise ValueError("Invalid simulation or run name")
    if config["image_snapshots"] == "all":
        config["image_snapshots"] = list(WINDOW)
    snaps = config["image_snapshots"]
    if not snaps or len(snaps) != len(set(snaps)) or not set(snaps) <= set(WINDOW):
        raise ValueError("Invalid image snapshots")
    if (not config["views"] or len(config["views"]) != len(set(config["views"]))
            or not set(config["views"]) <= {"v0", "v1", "v2", "v3"}
            or not config["products"] or len(config["products"]) != len(set(config["products"]))
            or not set(config["products"]) <= {"idealized", "realistic"}):
        raise ValueError("Invalid image products or cameras")
    if not 1 <= config["workers"] <= 4 or config["request_interval_seconds"] < 1:
        raise ValueError("Set one to four workers and at least one second between TNG requests")
    if min(config["transfer_gib"], config["disk_reserve_gib"]) <= 0 or config["histories"] < 1:
        raise ValueError("Invalid collection limits")
    return config


def read_group_field(path, field, object_type):
    with h5py.File(path, "r") as file:
        found = [key for key in (field, f"{object_type}/{field}") if key in file]
        if len(found) != 1:
            raise ValueError("Unknown group-catalogue subset layout")
        return file[found[0]][...]


def group_field(store, sim, snapshot, field, object_type="Subhalo"):
    query = urlencode({object_type: field})
    url = f"{ORIGIN}/api/{sim}/files/groupcat-{snapshot}/?{query}"
    relative = f"catalogues/{sim}/{snapshot}/{field}.hdf5"
    record = store.fetch(url, relative, lambda path: read_group_field(path, field, object_type))
    store.require(record)
    return read_group_field(store.root / relative, field, object_type)


def bulk_metadata(store, sim, workers, sample_size):
    definitions = (("SubhaloFlag", "Subhalo"), ("GroupFirstSub", "Group"), ("GroupMass", "Group"))
    # The two all-FoF arrays are much larger than the SubhaloFlag subset.
    # Pilot-sized samples reuse cached FoF arrays and query individual FoFs elsewhere.
    jobs = [(snap, field, kind) for snap in WINDOW for field, kind in definitions
            if kind == "Subhalo" or sample_size >= 100
            or (store.root / f"catalogues/{sim}/{snap}/{field}.hdf5").is_file()]

    def load(job):
        snap, field, kind = job
        try:
            return (snap, field), group_field(store, sim, snap, field, kind)
        except SourceError as exc:
            if exc.status == "authentication_or_permission":
                raise
            return (snap, field), None

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return {key: value for key, value in pool.map(load, jobs) if value is not None}


def snapshot_times(store, sim):
    base = f"{ORIGIN}/api/{sim}/snapshots/"
    try:
        listing = store.json(base, f"catalogues/{sim}/snapshots.json")
    except SourceError as exc:
        if exc.status != "unavailable":
            raise
        listing = None
    if listing is not None:
        if not isinstance(listing, list) or len({entry["number"] for entry in listing}) != len(listing):
            raise ValueError("Malformed snapshot index")
        by_snap = {int(data["number"]): data for data in listing}
        if not set(WINDOW) <= set(by_snap):
            raise ValueError("Incomplete snapshot index")
    else:
        by_snap = {snap: store.json(snapshot_url(sim, snap), f"catalogues/{sim}/{snap}/snapshot.json")
                   for snap in WINDOW}
    out = {}
    for snap in WINDOW:
        data = by_snap[snap]
        if ("number" in data and int(data["number"]) != snap) or ("snap" in data and int(data["snap"]) != snap):
            raise ValueError("Incorrect snapshot in API response")
        out[snap] = float(data["redshift"])
    if any(out[first] <= out[second] for first, second in zip(WINDOW, WINDOW[1:])):
        raise ValueError("Nonchronological snapshot redshifts")
    return out


def _full_tree_ok(path, head, nodes):
    with h5py.File(path, "r") as file:
        ids = file["SubhaloID"][...]
        snaps = file["SnapNum"][...]
        subfind = file["SubfindID"][...]
        indexes = np.flatnonzero(ids == head)
        if len(indexes) != 1 or snaps[indexes[0]] != 91 or subfind[indexes[0]] != nodes[-1]["SubfindID"]:
            raise ValueError("Full-tree anchor disagrees with MPB")
        if not {row["SubhaloID"] for row in nodes} <= set(ids):
            raise ValueError("Full tree omits MPB nodes")


def history(store, sim, candidate, times, full_trees, audit, workers, bulk):
    tid = candidate["trajectory_id"]
    descendant = candidate["descendant_subfind"]
    base = subhalo_url(sim, 91, descendant)
    tree_name = f"merger_trees/{sim}/91/{descendant}"
    mpb_path = f"{tree_name}/mpb.hdf5"
    record = store.fetch(base + "sublink/mpb.hdf5", mpb_path,
                         lambda path: read_mpb(path, 91, descendant, FIELDS))
    result = dict(trajectory_id=tid, mpb_status=record["status"], mpb_path=mpb_path,
                  full_status="not_requested", full_path=None)
    if record["status"] != "verified":
        return result, [], []
    branch = read_mpb(store.root / mpb_path, 91, descendant, FIELDS)
    all_nodes = [dict(trajectory_id=tid, simulation=sim, snapshot=row["SnapNum"],
                      subfind=row["SubfindID"], TreeID=row["TreeID"]) for row in branch]
    if full_trees:
        path = f"{tree_name}/full.hdf5"
        full = store.fetch(base + "sublink/full.hdf5", path,
                           lambda value: _full_tree_ok(value, branch[-1]["SubhaloID"], branch))
        result.update(full_status=full["status"], full_path=path)
    def read_node(node):
        snap, subfind = node["SnapNum"], node["SubfindID"]
        path = f"catalogues/{sim}/{snap}"
        status = []
        group = None
        if (flags := bulk.get((snap, "SubhaloFlag"))) is not None:
            node["SubhaloFlag"] = int(flags[subfind])
        missing = [field for field in FIELDS if field not in node and field != "Group_M_Crit200"]
        audit_fields = []
        if missing or audit:
            try:
                info = store.json(subhalo_url(sim, snap, subfind) + "info.json",
                                  f"{path}/subhalos/{subfind}.json")
                if not isinstance(info, dict) or not set(info) & set(FIELDS):
                    raise ValueError("Unrecognized subhalo info.json")
                audit_fields = compare_fields(node, info) if audit else []
                node.update({field: info[field] for field in missing if field in info})
            except SourceError as exc:
                status.append(f"subhalo:{exc.status}")
        group_id = node.get("SubhaloGrNr")
        if group_id is not None and group_id >= 0:
            names = ("GroupFirstSub", "GroupMass")
            if all((snap, name) in bulk for name in names):
                group = {name: bulk[snap, name][group_id].item() for name in names}
            if group is None or audit:
                group = read_fof(snap, group_id, path, status, group)
        if audit_fields:
            status.append("api_metadata_mismatch")
        props = physical(node, snap, times[snap], group)
        reasons = []
        if props["subhalo_quality_flag"] == 0:
            reasons.append("quality_flag")
        if props["stellar_mass_msun"] is not None and props["stellar_mass_msun"] < SIMULATIONS[sim]:
            reasons.append("stellar_mass_threshold")
        return dict(
            trajectory_id=tid, simulation=sim, snapshot=snap, subfind=subfind,
            descendant_snapshot=91, descendant_subfind=descendant,
            **{field: node.get(field) for field in TREE_FIELDS},
            **props, metadata_flags=status, audit_mismatch_fields=audit_fields,
            below_catalogue_criteria=reasons,
        )

    def read_fof(snap, group_id, path, status, bulk_group):
        try:
            group = store.json(snapshot_url(sim, snap) + f"halos/{group_id}/info.json",
                               f"{path}/halos/{group_id}.json")
            if not isinstance(group, dict) or not {"GroupFirstSub", "GroupMass", "Group_M_Crit200"} & set(group):
                raise ValueError("Unrecognized halo info.json")
            return group
        except SourceError as exc:
            status.append(f"halo:{exc.status}")
            return bulk_group

    with ThreadPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(read_node, (node for node in branch if node["SnapNum"] in times)))
    return result, rows, all_nodes


def image_requests(histories, inventory, config):
    targets = list(product(config["products"], config["views"]))
    images = []
    for row in histories:
        for kind, view in targets:
            key = row["simulation"], row["snapshot"], row["subfind"], kind, view
            url = inventory.get(key)
            images.append(dict(simulation=key[0], snapshot=key[1], subfind=key[2],
                               trajectory_id=row["trajectory_id"], product=kind, view=view,
                               redshift=row["redshift"], source_url=url, image_listed=url is not None,
                               requested=row["snapshot"] in config["image_snapshots"]))
    return images


def collect_image(store, item, config, mapping, retry_missing):
    result = dict(**item, download_status="not_requested", validation_status="not_run",
                  raw_path=None, bytes=None, sha256=None, layout_path=None, scientific_path=None,
                  rgb_path=None, coverage_path=None, controlled_path=None, image_metadata=None,
                  rgb_status="not_run", controlled_status="not_run", qc_flags=[])
    if not item["requested"]:
        return result
    if not item["image_listed"]:
        result["download_status"] = "inventory_unlisted"
        return result
    base = f'{item["simulation"]}/{item["snapshot"]}/{item["subfind"]}/{item["product"]}_{item["view"]}'
    relative = f"raw/{base}.fits"
    record = store.fetch(item["source_url"], relative, inspect_fits, retry_missing)
    result.update(download_status=record["status"], bytes=record["bytes"], sha256=record["sha256"])
    if record["status"] != "verified":
        return result
    raw = store.root / relative
    layout = f'processed/layouts/{base}.{record["sha256"][:16]}.json'
    if not (store.root / layout).exists():
        write_json(store.root / layout, inspect_fits(raw))
    result.update(raw_path=relative, layout_path=layout)
    if item["product"] not in mapping:
        result.update(validation_status="mapping_required")
        return result
    options = {key: config.get(key) for key in ("rgb", "physical_fov_kpc", "physical_pixel_kpc")}
    folder = signature([mapping[item["product"]], options, record["sha256"]])
    identity = store.root / "processed" / folder / f"{base}.json"
    if identity.exists():
        cached = json.loads(identity.read_text())
        artifact_keys = ("scientific_path", "controlled_path", "rgb_path", "coverage_path")
        if all((store.root / cached[key]).is_file() for key in artifact_keys if cached.get(key)):
            return {**result, **cached}
    try:
        arrays, meta = extract(raw, item["product"], mapping, item, item["redshift"])
    except (ValueError, IndexError, KeyError, OSError, TypeError, RuntimeError) as exc:
        result.update(validation_status="band_or_header_invalid", qc_flags=[str(exc)])
        return result
    detail = {key: value for key, value in meta.items() if key != "headers"}
    native = f"processed/{folder}/native/{base}.npz"
    est = sum(array.nbytes for array in arrays.values()) * 2
    try:
        store.check_output(est)
    except SourceError as exc:
        result["validation_status"] = exc.status
        return result
    save_arrays(store.root / native, arrays)
    qc_flags = []
    if meta["nonfinite"]:
        qc_flags.append("nonfinite_pixels")
    if any(values["unit"] is None for values in meta["bands"].values()):
        qc_flags.append("unknown_flux_unit")
    if not meta["primary"].get("camera_direction"):
        qc_flags.append("camera_vector_unverified")
    if not meta["primary"].get("camera_roll"):
        if meta["primary"].get("camera_roll") is None:
            qc_flags.append("camera_roll_unverified")
    extras = dict(validation_status="passed" if not meta["nonfinite"] else "nonfinite_pixels",
                  scientific_path=native, image_metadata=json.dumps(detail, allow_nan=False),
                  qc_flags=qc_flags, rgb_path=None, coverage_path=None, controlled_path=None,
                  rgb_status="not_requested", controlled_status="not_requested")
    if config.get("physical_fov_kpc") and item["product"] == "idealized":
        cropped = f"processed/{folder}/physical/{base}.npz"
        try:
            scale = config.get("physical_pixel_kpc", .1)
            save_arrays(store.root / cropped, controlled(arrays, meta, config["physical_fov_kpc"], scale))
            detail["controlled"] = {"unit": "nanomaggies/pixel", "physical_kpc_per_pixel": scale,
                                    "field_of_view_kpc": config["physical_fov_kpc"]}
            extras.update(controlled_path=cropped, controlled_status="written",
                          image_metadata=json.dumps(detail, allow_nan=False))
        except ValueError as exc:
            extras.update(controlled_status=str(exc))
    if config.get("rgb"):
        rgb_path = f"processed/{folder}/rgb/{base}.png"
        coverage_path = f"processed/{folder}/rgb/{base}.coverage.npz"
        try:
            rgb, coverage = model_image(arrays, meta, config["rgb"])
            atomic(store.root / rgb_path, lambda temp: Image.fromarray(rgb).save(temp, format="PNG"))
            save_arrays(store.root / coverage_path, {"coverage": coverage})
            extras.update(rgb_path=rgb_path, coverage_path=coverage_path,
                          rgb_status="complete_coverage" if np.allclose(coverage, 1) else "partial_coverage")
        except ValueError as exc:
            extras.update(rgb_status=str(exc))
    write_json(identity, extras)
    return {**result, **extras}


def run_collection(root, config, client, stage, mapping=None, retry_missing=False):
    root = Path(root)
    mapping = mapping or {}
    sim = config["simulation"]
    run_dir = root / "manifests" / config["run"]
    with collection_lock(root):
        store = Store(root, client, int(config["transfer_gib"] * GIB), int(config["disk_reserve_gib"] * GIB))
        if (run_dir / "config.json").exists():
            previous = json.loads((run_dir / "config.json").read_text())
            chosen = {key: value for key, value in config.items() if key not in EXECUTION_SETTINGS}
            recorded = {key: value for key, value in previous.items() if key not in EXECUTION_SETTINGS}
            if chosen != recorded:
                raise ValueError("Scientific config changed. Choose a new run name to retain reproducibility.")
        write_json(run_dir / "config.json", config)
        selection = {(config.get("selection_product", "idealized"), config.get("selection_view", "v3"))}
        products = set(product(config["products"], config["views"]))
        inventory = load_inventory(store, sim, selection | products, config["workers"])
        table(run_dir / "inventory.parquet", [
            dict(simulation=key[0], snapshot=key[1], subfind=key[2], product=key[3],
                 view=key[4], source_url=url) for key, url in sorted(inventory.items())
        ], schema.INVENTORY)
        if stage == "inventory":
            return run_dir
        times = snapshot_times(store, sim)
        masses = group_field(store, sim, 91, "SubhaloMassType")
        flags = group_field(store, sim, 91, "SubhaloFlag")
        candidates, selected = plan_sample(sim, masses[:, 4], flags, inventory, selection, config["histories"],
                                           config["seed"], config.get("descendants", ()))
        table_batches(run_dir / "candidates.parquet", candidates, schema.CANDIDATES)
        tree_records, histories, all_nodes = [], [], []
        bulk = bulk_metadata(store, sim, config["workers"], len(selected)) if config.get("bulk_metadata") and selected else {}
        def read_history(item):
            i, candidate = item
            return history(store, sim, candidate, times, config.get("full_trees", True),
                           i < config.get("api_audit_histories", 0), 1, bulk)

        # History numbers follow deterministic candidate order even if requests finish out of order.
        with ThreadPoolExecutor(max_workers=config["workers"]) as pool:
            for tree, history_rows, nodes in pool.map(read_history, enumerate(selected)):
                tree_records.append(tree)
                histories.extend(history_rows)
                all_nodes.extend(nodes)
        table(run_dir / "trees.parquet", tree_records, schema.TREE)
        table(run_dir / "history.parquet", histories, schema.HISTORY)
        table(run_dir / "lineage_nodes.parquet", all_nodes, schema.LINEAGE)
        table(run_dir / "splits.parquet", splits(histories, config["seed"], all_nodes), schema.SPLIT)
        requested = image_requests(histories, inventory, config)
        table(run_dir / "availability.parquet", requested, schema.AVAILABILITY)
        if stage == "catalogue":
            return run_dir

        def collect(item):
            try:
                return collect_image(store, item, config, mapping, retry_missing)
            except SourceError as exc:
                return dict(**item, download_status="processing_deferred", validation_status=exc.status,
                            raw_path=None, bytes=None, sha256=None, layout_path=None, scientific_path=None,
                            rgb_path=None, coverage_path=None, controlled_path=None, image_metadata=None,
                            rgb_status="not_run", controlled_status="not_run", qc_flags=[])

        with ThreadPoolExecutor(max_workers=config["workers"]) as pool:
            images = list(pool.map(collect, requested))
        write_json(run_dir / "fits_mapping.json", mapping)
        table(run_dir / "images.parquet", images, schema.IMAGES)
        write_json(run_dir / "transfer.json", {"bytes_this_invocation": store.transferred})
    return run_dir
