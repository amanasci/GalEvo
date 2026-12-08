"""Plot all pilot histories on a single t-SNE embedding of their time points."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from sklearn import __version__ as sklearn_version
from sklearn.manifold import TSNE, trustworthiness

from galaxy_evolution.io import rows, table, write_json

EPOCHS = (72, 78, 84, 91)
COLORS = {72:"#72278e", 78:"#2776b0", 84:"#11816b", 91:"#c75917"}
MARKERS = {72:"o", 78:"s", 84:"^", 91:"D"}
SEED = 20261208
PERPLEXITY = 12


def arrow(ax, source, target, color, width, opacity):
    ax.annotate("", xy=target, xytext=source,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=width,
                                alpha=opacity, shrinkA=3, shrinkB=4,
                                mutation_scale=11), zorder=2)


def axes_style(ax, limits):
    ax.set(xlim=limits[0], ylim=limits[1], aspect="equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("#dbe2e8")


def epoch_legend(figure, meta, y):
    links = []
    for snap in EPOCHS:
        z = next(row["redshift"] for row in meta if row["snapshot"] == snap)
        links.append(Line2D([], [], marker=MARKERS[snap], linestyle="none", color=COLORS[snap],
                            markersize=7, label=f"Snap {snap}  ·  z={z:.2f}"))
    figure.legend(handles=links, loc="lower center", bbox_to_anchor=(.5,y),
                  ncol=4, frameon=False, fontsize=10)


def markers(ax, xy, meta, indices, size):
    for snap in EPOCHS:
        ix = [i for i in indices if meta[i]["snapshot"] == snap]
        if ix:
            ax.scatter(*xy[ix].T, s=size, color=COLORS[snap], marker=MARKERS[snap],
                       edgecolor="white", linewidth=.65, zorder=3)


def plots(folder, xy, meta, tracks):
    minimum, maximum = xy.min(0),xy.max(0)
    margin = (maximum-minimum).max() * .07
    limits = tuple(zip(minimum-margin, maximum+margin, strict=True))
    fig, ax = plt.subplots(figsize=(9.5, 8.5))
    fig.subplots_adjust(left=.07, right=.96, bottom=.16, top=.82)
    fig.suptitle("The 20 galaxy histories on one t-SNE map", x=.07, y=.967, ha="left",
                 fontsize=22, weight="bold")
    fig.text(.07,.91,"AstroPT-89M · 75 images · arrows point toward later snapshots",
             color="#455c70", fontsize=11)
    axes_style(ax, limits)
    palette = plt.get_cmap("tab20")
    for i, ix in enumerate(tracks.values()):
        for a, b in zip(ix[:-1], ix[1:]):
            arrow(ax, xy[a], xy[b], palette(i), 1.45, .80)
    markers(ax,xy,meta,range(len(meta)),56)
    ax.set(xlabel="t-SNE 1",ylabel="t-SNE 2")
    epoch_legend(fig,meta,.077)
    fig.text(.07,.037,"Segments link available snapshots. A family with one image contributes a point.",
             color="#536477",fontsize=9)
    fig.savefig(folder/"trajectory_tsne_overview.png", dpi=175)
    plt.close(fig)

    fig, panels = plt.subplots(4, 5, figsize=(14.8, 11))
    fig.subplots_adjust(left=.04,right=.97,bottom=.115,top=.875,wspace=.16,hspace=.37)
    fig.suptitle("t-SNE trajectories, one panel per galaxy family", x=.04, y=.972, ha="left",
                 fontsize=22, weight="bold")
    fig.text(.041,.927,"Same coordinates in all panels · faint points show the rest of the pilot",
             color="#455c70",fontsize=11)
    for ax, (tid, ix) in zip(panels.flat,tracks.items(),strict=True):
        axes_style(ax, limits)
        ax.scatter(*xy.T, s=6, color="#8798a8", alpha=.18, zorder=1)
        for a, b in zip(ix[:-1], ix[1:]):
            arrow(ax, xy[a], xy[b], "#243e55", 1.7, .95)
        markers(ax,xy,meta,ix,40)
        label = "one image" if len(ix)==1 else f"{len(ix)} epochs"
        ax.set_title(f"{tid.split(':')[-1]}  ·  {label}",fontsize=9,loc="left",pad=5)
    epoch_legend(fig,meta,.051)
    fig.text(.041,.023,
             "Each panel is labeled by the snapshot-91 Subfind ID. t-SNE emphasizes local neighborhoods.",
             color="#536477",fontsize=9)
    fig.savefig(folder/"trajectory_tsne_all_families.png", dpi=165)
    plt.close(fig)


def main(folder):
    meta = rows(folder/"epochs.parquet")
    with np.load(folder/"embeddings.npz",allow_pickle=False) as em:
        values = em["realistic"].mean(axis=1)
    assert values.shape == (75,768) and np.isfinite(values).all()
    tsne = TSNE(n_components=2, perplexity=PERPLEXITY, max_iter=2000, method="exact",
                metric="euclidean", init="pca", learning_rate="auto", random_state=SEED)
    xy = tsne.fit_transform(values)
    assert np.isfinite(xy).all()
    ids = sorted({r["trajectory_id"] for r in meta},key=lambda s:int(s.split(":")[-1]))
    tracks = {tid:sorted((i for i,r in enumerate(meta) if r["trajectory_id"]==tid),
                         key=lambda i:meta[i]["snapshot"]) for tid in ids}
    assert len(tracks)==20 and sum(len(ix)-1 for ix in tracks.values())==55
    table(folder/"trajectory_tsne_points.parquet",
          [dict(**row, tsne_1=float(x),tsne_2=float(y)) for row,(x,y) in zip(meta,xy,strict=True)])
    score = trustworthiness(values,xy,n_neighbors=5)
    write_json(folder/"trajectory_tsne_settings.json", dict(
        model="AstroPT-89M", condition="evolving DR8-like render, mean over eight sky draws",
        n_epochs=len(meta), trajectories=len(tracks), input_dimensions=values.shape[1],
        perplexity=PERPLEXITY, random_state=SEED, sklearn=sklearn_version, iterations=2000,
        metric="euclidean", method="exact", init="pca", learning_rate="auto",
        trustworthiness_k5=float(score)))
    plots(folder,xy,meta,tracks)
    print(f"Rendered 75 points, 20 families and 55 links. Neighborhood trustworthiness at k=5: {score:.3f}")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,default=Path("data/phase2/astropt-89m"))
    main(parser.parse_args().work)
