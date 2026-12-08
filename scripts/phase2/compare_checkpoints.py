"""Compare the same pilot exposures across two AstroPT checkpoints."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from galaxy_evolution.io import rows, write_json

CONDITIONS = ("realistic", "frozen", "fixed_geometry")
NAMES = ("Evolving\nDR8-like", "Fixed galaxy\nreobserved", "Evolving\ncommon geometry")


def compare(base, followup):
    first = rows(base/"epochs.parquet")
    second = rows(followup/"epochs.parquet")
    if first != second or len(first) != 75:
        raise ValueError("Checkpoint comparison requires identical pilot epochs and geometry")
    with np.load(base/"preview_rgb.npz") as a, np.load(followup/"preview_rgb.npz") as b:
        np.testing.assert_array_equal(a["panels"], b["panels"])
    with np.load(base/"embeddings.npz") as a, np.load(followup/"embeddings.npz") as b:
        np.testing.assert_array_equal(a["noise_tile"], b["noise_tile"])
        for store in (a, b):
            for arm in CONDITIONS:
                if not np.isfinite(store[arm]).all():
                    raise ValueError(f"Nonfinite {arm} embeddings")
            final = [row["snapshot"] == 91 for row in first]
            np.testing.assert_array_equal(store["realistic"][final], store["frozen"][final])
            np.testing.assert_array_equal(store["realistic"][final], store["fixed_geometry"][final])
    result = {}
    for work, name in ((base, "AstroPT-1M"), (followup, "AstroPT-89M")):
        by_cluster = json.loads((work/"snapshot_clustering.json").read_text())["conditions"]
        by_track = json.loads((work/"trajectory_metrics.json").read_text())
        settings = json.loads((work/"run_settings.json").read_text())
        if settings.get("model_label", name) != name or not settings["embeddings_match_upstream"]:
            raise ValueError("Unexpected checkpoint label or upstream check")
        conditions = {}
        for arm in CONDITIONS:
            cond = by_cluster[arm]
            traj = by_track[arm]
            conditions[arm] = dict(
                best_k=cond["best_k"], snapshot_ari=cond["snapshot_ari"],
                silhouette_k2=cond["silhouette"]["2"], silhouette_k4=cond["silhouette"]["4"],
                two_cluster_sizes=cond["two_cluster_sizes"],
                held_tree_snapshot_balanced_accuracy=cond["held_tree_snapshot_balanced_accuracy"],
                next_epoch_top1=traj["top1"], steps=traj["steps"],
                shortest_chronological=traj["chronological_shortest"],
                complete_tracks=traj["complete_tracks"])
        result[name] = dict(conditions=conditions, checkpoint_sha256=settings["checkpoint_sha256"],
                            parameter_count=settings["parameter_count"],
                            dimensions=settings["checkpoint_args"]["n_embd"],
                            noise=by_track["noise_and_frozen_controls"])
    write_json(followup/"checkpoint_comparison.json", {"epochs":len(first), "models":result})
    plot(followup, result)
    print(json.dumps(result, indent=2))


def plot(folder, result):
    metrics = (
        ("Snapshot clustering", "ARI at forced k = 4", "snapshot_ari", 1.0),
        ("Snapshot prediction", "Held-tree balanced accuracy (%)", "held_tree_snapshot_balanced_accuracy", 100.0),
        ("Galaxy identity", "Next-epoch top-1 matches (of 55)", "next_epoch_top1", 1.0),
    )
    fig, panels = plt.subplots(1, 3, figsize=(12.6, 5.2))
    fig.subplots_adjust(left=.075, right=.98, top=.76, bottom=.23, wspace=.4)
    fig.suptitle("Does a larger AstroPT checkpoint change the result?", x=.074, y=.965,
                 fontsize=20, fontweight="bold", ha="left")
    fig.text(.075, .865, "Same 75 images, noise realizations and matched controls", fontsize=11, color="#40556b")
    x = np.arange(3)
    for ax, (heading, units, field, scale) in zip(panels, metrics, strict=True):
        for j, (name, color) in enumerate(zip(result, ("#7c8798", "#235f85"), strict=True)):
            values = [result[name]["conditions"][arm][field] * scale for arm in CONDITIONS]
            bars = ax.bar(x + (.36*j-.18), values, .34, label=name, color=color)
            fmt = "%.2f" if field == "snapshot_ari" else ("%.0f" if "top1" in field else "%.1f")
            ax.bar_label(bars, fmt=fmt, fontsize=8, padding=3)
        ax.set_title(heading, loc="left", fontweight="bold", fontsize=11)
        ax.set_ylabel(units, fontsize=9)
        ax.set_xticks(x, NAMES, fontsize=8)
        ax.axhline(0, color="#5b616a", lw=.8)
        if "accuracy" in field:
            ax.axhline(25, color="#7c8798", ls=":", lw=1)
        ax.grid(axis="y", alpha=.2)
        ax.margins(y=.18)
    handles, labels = panels[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5,.035))
    fig.savefig(folder/"checkpoint_comparison.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("data/phase2"))
    parser.add_argument("--followup", type=Path, default=Path("data/phase2/astropt-89m"))
    args = parser.parse_args()
    compare(args.base, args.followup)
