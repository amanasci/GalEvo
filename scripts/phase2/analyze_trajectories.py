"""Describe pilot AstroPT paths and matched null controls in embedding space."""
import argparse
import json
from collections import defaultdict
from itertools import combinations, permutations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from galaxy_evolution.io import rows, table, write_json
from galaxy_evolution.preprocess import save_arrays

EPOCHS = (72, 78, 84, 91)
COLORS = dict(zip(EPOCHS, ("#443983", "#31688e", "#35b779", "#d59105"), strict=True))
ARMS = ("ideal", "psf", "realistic", "frozen", "fixed_geometry", "random_realistic", "map_psf_realistic", "map_psf_frozen")


def grouped(metadata):
    found = defaultdict(list)
    for i, row in enumerate(metadata):
        found[row["trajectory_id"]].append(i)
    return {key: sorted(v, key=lambda i: metadata[i]["snapshot"]) for key, v in found.items()}


def summarize(points, metadata, tracks, include=None):
    wanted = {i for tid, group in tracks.items() if include is None or tid in include for i in group}
    by_snap = {snap: np.array([i for i, r in enumerate(metadata) if i in wanted and r["snapshot"] == snap])
               for snap in EPOCHS}
    offsets, ranks, chance, ratios = [], [], [], []
    times = np.array([r["snapshot"] for r in metadata])
    for path in tracks.values():
        if not set(path) <= wanted:
            continue
        for a, b in zip(path[:-1], path[1:]):
            choices = by_snap[times[b]]
            choices = choices[choices != b]
            if not len(choices):
                continue
            matched = np.linalg.norm(points[a]-points[b])
            other = np.linalg.norm(points[a]-points[choices], axis=1)
            offsets.append(matched)
            ratios.append(matched / np.median(other))
            ranks.append(np.sum(other < matched) + 1)
            chance.append(1/(1+len(other)))
    orders, best = [], []
    complete = [path for path in tracks.values() if len(path) == 4 and set(path) <= wanted]
    for path in complete:
        region = points[path]
        distance = np.linalg.norm(region[:, None]-region[None], axis=-1)
        ordering = [sum(distance[a, b] for a, b in zip(p[:-1], p[1:])) for p in permutations(range(4))]
        orders.append(ordering[0] / np.mean(ordering))
        best.append(np.isclose(ordering[0], min(ordering), rtol=1e-10, atol=0))
    return dict(steps=len(ranks), complete_tracks=len(complete),
                median_step=float(np.median(offsets)) if offsets else None,
                median_same_to_other_distance=float(np.median(ratios)) if ratios else None,
                top1=int(np.sum(np.array(ranks)==1)), expected_random_top1=float(np.sum(chance)),
                ordered_to_shuffled_path_median=float(np.median(orders)) if orders else None,
                chronological_shortest=int(sum(best)))


def track_steps(draws, metadata, tracks):
    a, b = np.array([(a, b) for path in tracks.values() for a, b in zip(path[:-1], path[1:])]).T
    seed_a, seed_b = np.array(list(combinations(range(draws["realistic"].shape[1]), 2))).T
    real, frozen = draws["realistic"], draws["frozen"]
    real_steps = np.linalg.norm(real[b]-real[a], axis=-1)
    frozen_steps = np.linalg.norm(frozen[b]-frozen[a], axis=-1)
    jitter = np.linalg.norm(real[:, seed_a]-real[:, seed_b], axis=-1)
    actual_frozen = np.linalg.norm(real-frozen, axis=-1)
    prev = np.array([r["snapshot"] != 91 for r in metadata])
    return dict(individual_draw_step_median=float(np.median(real_steps)),
                frozen_draw_step_median=float(np.median(frozen_steps)),
                same_frame_noise_repeat_median=float(np.median(jitter)),
                paired_real_minus_frozen_median=float(np.median(real_steps-frozen_steps)),
                paired_bigger_than_frozen_step_fraction=float(np.mean(real_steps>frozen_steps)),
                early_actual_vs_frozen_same_noise_median=float(np.median(actual_frozen[prev])))


def plot_paths(work, metadata, points, tracks, model_label):
    center = points["realistic"].mean(axis=0)
    _, singular, axes = np.linalg.svd(points["realistic"]-center, full_matrices=False)
    explained = (singular**2/(singular**2).sum())[:2]
    xy = {key: (value-center) @ axes[:2].T for key, value in points.items()}
    coords = np.concatenate([xy["realistic"], xy["frozen"]])
    extent = np.max(np.abs(coords), axis=0) * 1.10
    fig, panels = plt.subplots(4, 5, figsize=(13, 10), sharex=True, sharey=True)
    fig.subplots_adjust(left=.07, right=.98, bottom=.12, top=.88, wspace=.17, hspace=.37)
    for (tid, order), ax in zip(tracks.items(), panels.flat, strict=True):
        r, f = xy["realistic"][order], xy["frozen"][order]
        ax.plot(*f.T, "--", color="#7b8189", lw=1.1)
        ax.plot(*r.T, color="#233548", lw=1.1)
        for i, point in zip(order, r, strict=True):
            ax.scatter(*point, color=COLORS[metadata[i]["snapshot"]], s=28, edgecolor="white",
                       linewidth=.35, zorder=3)
        ax.set(xlim=(-extent[0], extent[0]), ylim=(-extent[1], extent[1]))
        ax.set_title(tid.split(":")[-1], loc="left", fontsize=9, fontweight="bold")
        ax.grid(alpha=.16)
        ax.tick_params(labelsize=7)
        for side in ax.spines.values():
            side.set_color("#dce1e7")
    fig.suptitle("AstroPT paths for the 20 pilot galaxies", x=.07, ha="left", fontsize=21, fontweight="bold")
    fig.text(.071,.925, f"Frozen {model_label} · Legacy DR8 PSF and sky noise · averages over eight skies",
             color="#40556b", fontsize=11)
    fig.supxlabel(f"PC1 ({explained[0]:.0%} of variance)", y=.079)
    fig.supylabel(f"PC2 ({explained[1]:.0%} of variance)", x=.02)
    handles = [Line2D([0],[0],color=COLORS[s],marker="o",linestyle="none",label=f"Snapshot {s}") for s in EPOCHS]
    handles.append(Line2D([0],[0],color="#7b8189",linestyle="--",label="Fixed snapshot-91 galaxy, reobserved"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.52,.012), fontsize=9, ncol=5, frameon=False)
    fig.savefig(work/"trajectory_pca.png", dpi=170)
    plt.close(fig)
    save_arrays(work/"pca_basis.npz", {"center":center, "basis":axes[:2], "explained":explained})
    return explained.tolist(), xy


def plot_example(work, metadata, tracks):
    with np.load(work/"preview_rgb.npz") as n:
        pictures = n["panels"]
    tid = "TNG50-1:91:13"
    order = tracks[tid]
    fig, axes = plt.subplots(4, 4, figsize=(8.8, 8.8))
    fig.subplots_adjust(left=.14, right=.98, top=.88, bottom=.035, hspace=.06, wspace=.05)
    for row, desc in enumerate(("Ideal", "PSF only", "PSF + sky", "Fixed galaxy\nPSF + sky")):
        axis = axes[row,0]
        axis.text(-.12,.5,desc,transform=axis.transAxes,ha="right",va="center",fontsize=10)
        for col, i in enumerate(order):
            ax = axes[row,col]
            ax.imshow(pictures[i,row])
            if row == 0:
                ax.set_title(f'{metadata[i]["snapshot"]}, z={metadata[i]["redshift"]:.2f}',fontsize=10)
            ax.set_axis_off()
    fig.suptitle("What AstroPT sees", y=.975, x=.14, ha="left", fontsize=21, fontweight="bold")
    fig.text(.14,.926, "TNG50-1:91:13 · 33.5″ field · identical noise for each matched comparison", fontsize=10)
    fig.savefig(work/"input_comparison.png", dpi=160)
    plt.close(fig)


def main(work):
    metadata = rows(work/"epochs.parquet")
    tracks = grouped(metadata)
    with np.load(work/"embeddings.npz") as raw:
        draws = {key: raw[key] for key in (*ARMS, "realistic_layers") if key in raw}
    points = {key: x.mean(axis=1) if x.ndim == 3 else x for key, x in draws.items() if key in ARMS}
    result = {key: summarize(point, metadata, tracks) for key, point in points.items()}
    result["layers_realistic"] = [summarize(draws["realistic_layers"][:,:,i].mean(axis=1), metadata, tracks)
                                  for i in range(draws["realistic_layers"].shape[2])]
    tree = {tid: metadata[path[0]]["TreeID"] for tid, path in tracks.items()}
    from collections import Counter
    top_tree = Counter(tree.values()).most_common(1)[0][0]
    result["excluding_largest_tree"] = summarize(points["realistic"], metadata, tracks,
                                                 {tid for tid in tracks if tree[tid] != top_tree})
    result["eight_single_draws"] = [summarize(draws["realistic"][:, i], metadata, tracks)
                                    for i in range(draws["realistic"].shape[1])]
    result["noise_and_frozen_controls"] = track_steps(draws, metadata, tracks)
    result["map_psf_controls"] = track_steps(
        {"realistic": draws["map_psf_realistic"], "frozen": draws["map_psf_frozen"]}, metadata, tracks)
    result["epochs"], result["trajectories"] = len(metadata), len(tracks)
    model_label = json.loads((work/"run_settings.json").read_text()).get("model_label", "AstroPT-1M")
    result["pca_explained_fraction"], xy = plot_paths(work, metadata, points, tracks, model_label)
    table(work/"pca_points.parquet", [{**m, **{f"{arm}_pc{axis+1}": float(xy[arm][i, axis])
           for arm in ("realistic","frozen") for axis in range(2)}} for i, m in enumerate(metadata)])
    plot_example(work, metadata, tracks)
    write_json(work/"trajectory_metrics.json", result)
    print({key: result[key] for key in (*ARMS,"noise_and_frozen_controls","excluding_largest_tree") if key in result})


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, default=Path("data/phase2"))
    main(cli.parse_args().work)
