"""Test for snapshot-aligned clusters without supplying snapshot labels to k-means."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, balanced_accuracy_score, silhouette_score
from sklearn.model_selection import LeaveOneGroupOut

from galaxy_evolution.io import rows, table, write_json

SEED = 81207
EPOCHS = (72, 78, 84, 91)
ARMS = {
    "realistic": "Evolving, DR8-like",
    "frozen": "Fixed galaxy, reobserved",
    "fixed_geometry": "Evolving, common geometry",
    "map_psf_realistic": "Evolving, broader PSF",
    "map_psf_frozen": "Fixed galaxy, broader PSF",
    "ideal": "Evolving, idealized",
    "psf": "Evolving, PSF only",
}
COLORS = ("#443983", "#31688e", "#35b779", "#d59105")


def kmeans(x, count):
    return KMeans(n_clusters=count, random_state=SEED, n_init=50).fit_predict(x)


def probe(x, snap, tree):
    estimates = np.empty_like(snap)
    for train, test in LeaveOneGroupOut().split(x, snap, tree):
        centers = np.stack([x[train][snap[train] == epoch].mean(axis=0) for epoch in EPOCHS])
        estimates[test] = np.asarray(EPOCHS)[cdist(x[test], centers).argmin(axis=1)]
    return float(balanced_accuracy_score(snap, estimates))


def calculate(x, snap, tree, shuffled):
    sweep = {}
    for k in range(2, 9):
        labels = kmeans(x, k)
        sweep[k] = float(silhouette_score(x, labels))
        if k == 2:
            two = labels
        if k == 4:
            four = labels
    cross = np.array([[(four[snap == s] == cluster).sum() for cluster in range(4)]
                      for s in EPOCHS])
    i, j = linear_sum_assignment(-cross)
    order = j[np.argsort(i)]
    relabel = np.argsort(order)[four]
    ari = float(adjusted_rand_score(snap, four))
    null = np.array([adjusted_rand_score(v, four) for v in shuffled])
    return dict(best_k=max(sweep, key=sweep.get), silhouette=sweep, snapshot_ari=ari,
                two_cluster_sizes=sorted(np.bincount(two).tolist(), reverse=True),
                snapshot_silhouette=float(silhouette_score(x, snap)),
                matched_accuracy=float(cross[i, j].sum() / len(snap)),
                counts=cross[:, order].tolist(), cluster_sizes=np.bincount(relabel).tolist(),
                within_track_null_ari_95=float(np.quantile(null, .95)),
                within_track_null_tail_fraction=float((1 + (null >= ari).sum()) / (len(null) + 1)),
                held_tree_snapshot_balanced_accuracy=probe(x, snap, tree)), relabel


def plot(work, points, snap, result):
    names = ("realistic", "frozen", "fixed_geometry")
    center = points["realistic"].mean(axis=0)
    _, singular, vectors = np.linalg.svd(points["realistic"] - center, full_matrices=False)
    var = singular**2 / np.sum(singular**2)
    projection = {k: (points[k]-center) @ vectors[:2].T for k in names}
    fig, ax = plt.subplots(2, 3, figsize=(12, 7.7))
    fig.subplots_adjust(left=.075, right=.975, top=.85, bottom=.151, hspace=.43, wspace=.34)
    fig.suptitle("Do four AstroPT clusters match the four snapshots?", x=.075, ha="left",
                 fontsize=20, fontweight="bold", y=.975)
    label = json.loads((work/"run_settings.json").read_text()).get("model_label", "AstroPT-1M")
    fig.text(.076, .917, f"{label} · {len(snap)} galaxy epochs · PCA for display · clustering in {len(center)} dimensions",
             color="#45566c", fontsize=11)
    cat = np.concatenate(list(projection.values()))
    xlo, ylo = cat.min(axis=0) - .021
    xhi, yhi = cat.max(axis=0) + .021
    handles = []
    for j, key in enumerate(names):
        top, bottom = ax[:, j]
        v = projection[key]
        for i, (k, c) in enumerate(zip(EPOCHS, COLORS, strict=True)):
            ix = snap == k
            h = top.scatter(*v[ix].T, c=c, s=29, alpha=.81, edgecolors="white", linewidths=.35,
                            label=f"Snapshot {k}")
            if j == 0:
                handles.append(h)
        top.set(xlim=(xlo,xhi), ylim=(ylo,yhi), xlabel=f"PC1 ({var[0]:.0%})",
                ylabel=f"PC2 ({var[1]:.0%})" if j == 0 else "")
        top.set_title(ARMS[key], loc="left", fontweight="bold", fontsize=11)
        top.grid(alpha=.2)
        top.tick_params(labelsize=8)
        counts = np.array(result[key]["counts"])
        bottom.imshow(counts, cmap="Blues", vmin=0, vmax=20)
        for i, n in np.ndenumerate(counts):
            bottom.text(i[1], i[0], str(n), ha="center", va="center",
                        color="white" if n >= 13 else "#243b53")
        bottom.set_xticks(np.arange(4), np.arange(1,5))
        bottom.set_yticks(np.arange(4), EPOCHS)
        bottom.set_xlabel("Forced cluster (k = 4)")
        if j == 0:
            bottom.set_ylabel("Snapshot")
        bottom.set_title(f'ARI {result[key]["snapshot_ari"]:.2f} · best k = {result[key]["best_k"]}',
                         fontsize=10)
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5,.021),
               frameon=False, ncol=4)
    fig.savefig(work/"snapshot_clustering.png", dpi=170)
    plt.close(fig)


def main(work):
    meta = rows(work/"epochs.parquet")
    snap = np.array([r["snapshot"] for r in meta])
    tree = np.array([r["TreeID"] for r in meta])
    tids = np.array([r["trajectory_id"] for r in meta])
    rng = np.random.default_rng(SEED)
    shuffled = np.tile(snap, (1999,1))
    for tid in sorted(set(tids)):
        indices = np.flatnonzero(tids == tid)
        shuffled[:,indices] = np.stack([rng.permutation(snap[indices]) for _ in shuffled])
    with np.load(work/"embeddings.npz") as product:
        values = {key: product[key] for key in ARMS}
    points = {k: x.mean(axis=1) if x.ndim == 3 else x for k, x in values.items()}
    result, clusters = {}, {}
    for key, x in points.items():
        result[key], clusters[key] = calculate(x, snap, tree, shuffled)
        if values[key].ndim == 3:
            result[key]["single_sky_ari"] = [float(adjusted_rand_score(snap, kmeans(draw,4)))
                                               for draw in values[key].transpose(1,0,2)]
    groups, sizes = np.unique(tree, return_counts=True)
    keep = tree != groups[sizes.argmax()]
    for name in ("realistic", "frozen", "fixed_geometry"):
        result[name]["ari_without_largest_tree"] = float(adjusted_rand_score(snap[keep], kmeans(points[name][keep],4)))
    out = dict(conditions=result, epochs=len(meta), unique_trees=len(groups), null_shuffles=len(shuffled))
    write_json(work/"snapshot_clustering.json", out)
    table(work/"snapshot_clusters.parquet", [{**r, **{k:int(v[i])+1 for k,v in clusters.items()}}
                                              for i, r in enumerate(meta)])
    plot(work, points, snap, result)
    for name, stats in result.items():
        print(name, 'best_k', stats["best_k"], 'silhouettes', {k:round(x,3) for k,x in stats["silhouette"].items()},
              'ARI', round(stats["snapshot_ari"],3), 'snapshot silhouette', round(stats["snapshot_silhouette"],3),
              'count',stats["counts"], 'probe',round(stats["held_tree_snapshot_balanced_accuracy"],3),
              'shuffle tail',stats["within_track_null_tail_fraction"],
              'single-skies',np.round(stats.get("single_sky_ari",[]),3))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("data/phase2"))
    main(parser.parse_args().work)
