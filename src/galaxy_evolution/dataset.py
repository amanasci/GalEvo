import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from PIL import Image

from .io import rows


class GalaxyDataset:
    def __init__(self, root, run="pilot", render_manifest=None):
        self.root = Path(root)
        self.directory = self.root / "manifests" / run
        self._histories = defaultdict(list)
        self.config = json.loads((self.directory / "config.json").read_text())
        self._images = {}
        self._renders = {}
        for row in rows(self.directory / "history.parquet"):
            self._histories[row["trajectory_id"]].append(row)
        index = self.directory / "images.parquet"
        availability = self.directory / "availability.parquet"
        for row in rows(index if index.exists() else availability):
            key = row["trajectory_id"], row["snapshot"], row["view"], row["product"]
            self._images[key] = row
        if render_manifest is not None:
            for row in rows(render_manifest):
                key = row["trajectory_id"], row["snapshot"], row["view"], row["product"]
                source = self._images.get(key)
                if (key in self._renders or source is None
                        or (source["simulation"], source["subfind"]) != (row["simulation"], row["subfind"])):
                    raise ValueError(f"Invalid render manifest row for source run {run}: {key}")
                self._renders[key] = row

    def trajectory_ids(self, simulation=None):
        return sorted(tid for tid, history in self._histories.items()
                      if simulation is None or history[0]["simulation"] == simulation)

    def get_physical_history(self, trajectory_id):
        if trajectory_id not in self._histories:
            raise KeyError(trajectory_id)
        return sorted(self._histories[trajectory_id], key=lambda row: row["snapshot"])

    def get_trajectory(self, trajectory_id, view="v3", product="idealized"):
        history = self.get_physical_history(trajectory_id)
        images = [self._images.get((trajectory_id, row["snapshot"], view, product)) for row in history]
        snapshots = [row["snapshot"] for row in history]
        listed = [bool(row and row["image_listed"]) for row in images]
        available = [bool(row and row.get("validation_status") == "passed") for row in images]
        verified = {snap for snap, exists in zip(snapshots, available, strict=True) if exists}
        requested = self.config["image_snapshots"]
        result = {"trajectory_id": trajectory_id, "history": history, "images": images,
                "snapshots": snapshots,
                "cosmic_times_gyr": [row["cosmic_time_gyr"] for row in history],
                "redshifts": [row["redshift"] for row in history],
                "requested_snapshots": requested,
                "missing_tree_snapshots": sorted(set(range(72, 92)) - set(snapshots)),
                "missing_requested_images": sorted(set(requested) - verified),
                "image_listed_mask": listed, "image_available_mask": available,
                "qc_flags": [row["metadata_flags"] + (image.get("qc_flags", []) if image else [])
                             for row, image in zip(history, images, strict=True)]}
        if self._renders:
            renders = [self._renders.get((trajectory_id, snap, view, product)) for snap in snapshots]
            result["renders"] = renders
            result["render_available_mask"] = [bool(row and row["status"] == "rendered") for row in renders]
        return result

    def get_image(self, trajectory_id, snapshot, view="v3", product="idealized",
                  representation="scientific", band=None):
        paths = {"scientific": "scientific_path", "controlled": "controlled_path",
                 "rgb": "rgb_path", "raw": "raw_path", "coverage": "coverage_path"}
        render_paths = {"legacy_rgb": "jpeg_path", "legacy_flux": "flux_path",
                        "legacy_coverage": "coverage_path"}
        self.get_physical_history(trajectory_id)
        key = trajectory_id, snapshot, view, product
        if representation in render_paths:
            path_key = render_paths[representation]
            row = self._renders.get(key)
        else:
            path_key = paths[representation]
            row = self._images.get(key)
        if not row or not row.get(path_key):
            return None
        path = self.root / row[path_key]
        if representation == "raw":
            return path
        if representation in {"rgb", "legacy_rgb"}:
            with Image.open(path) as rgb:
                return np.asarray(rgb).copy()
        with np.load(path, allow_pickle=False) as arrays:
            return arrays[band] if band else {key: arrays[key] for key in arrays.files}
