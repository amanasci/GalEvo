"""Test whether pilot galaxy histories share an embedding-space direction in time."""
import argparse
from itertools import combinations, product
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from galaxy_evolution.io import rows, table, write_json

CONDITIONS = {
    "realistic": ("Evolving images", "#184f76"),
    "frozen": ("Fixed galaxy, reobserved", "#9b4b2c"),
    "fixed_geometry": ("Evolving, common geometry", "#2f796d"),
    "residual": ("Evolving minus fixed control", "#705293"),
}


def unit(vectors):
    norm = np.linalg.norm(vectors, axis=-1, keepdims=True)
    if np.any(norm <= 0):
        raise ValueError("A time direction has zero length")
    return vectors / norm


def slopes(values, epochs, times):
    result = []
    for index in epochs:
        t = times[index]
        centered = t - t.mean()
        result.append(np.einsum("i,isd->sd", centered, values[index]) / np.sum(centered**2))
    return np.stack(result)


def quantify(s, groups, halves):
    results, family_scores = {}, {}
    tree_ids = np.unique(groups)
    pos = np.asarray(list(product((-1,1),repeat=len(tree_ids))), dtype=float)
    outside = ~np.eye(len(tree_ids),dtype=bool)
    for key in CONDITIONS:
        evaluations, tree_pair_scores, repeats = [], [], []
        for a, b in halves:
            x,y = (unit(s[key][:,ix].mean(1)) for ix in (a,b))
            repeats.append(float(np.median(np.sum(x*y,axis=1))))
            gx = np.stack([x[groups==g].mean(0) for g in tree_ids])
            gy = np.stack([y[groups==g].mean(0) for g in tree_ids])
            m = gx @ gy.T
            tree_pair_scores.append((m+m.T)/2)
            # The template excludes the entire target tree and weights each other tree once.
            xx = unit(np.stack([gx[tree_ids!=g].mean(0) for g in groups]))
            yy = unit(np.stack([gy[tree_ids!=g].mean(0) for g in groups]))
            evaluations.append((np.sum(x*yy,axis=1)+np.sum(y*xx,axis=1))/2)
        a = np.asarray(evaluations)
        med = np.median(a,axis=0)
        m = np.asarray(tree_pair_scores).mean(0)
        consensus = float(m[outside].mean())
        # Exploratory null. Reverse complete merger-tree slopes to preserve within-tree dependence.
        scores = np.einsum("si,ij,sj->s",pos,m*outside,pos)/outside.sum()
        results[key] = dict(median_family_cosine=float(np.median(med)),
            positive_families=int(np.sum(med>0)),
            split_half_repeatability=float(np.median(repeats)),
            cross_tree_mean_cosine=consensus,
            tree_sign_flip_one_sided_tail=float(np.mean(scores>=consensus-1e-12)))
        family_scores[key] = a
    return results, family_scores


def compare_consensus(s, groups, halves):
    trees = np.unique(groups)

    def consensus(condition, half):
        direction = unit(s[condition][:,half].mean(1))
        tree_means = np.stack([direction[groups==g].mean(0) for g in trees])
        return unit(tree_means.mean(0))

    scores = [(consensus("realistic",a) @ consensus("frozen",b)
               + consensus("realistic",b) @ consensus("frozen",a))/2 for a,b in halves]
    return float(np.median(scores))


def run(work):
    meta = rows(work/"epochs.parquet")
    times = np.asarray([r["cosmic_time_gyr"] for r in meta], dtype=np.float64)
    ids = sorted({r["trajectory_id"] for r in meta}, key=lambda x: int(x.split(":")[-1]))
    indices = [np.asarray([i for i,r in enumerate(meta) if r["trajectory_id"] == tid]) for tid in ids]
    assert len(ids) == 20 and len(meta) == 75
    available = np.asarray([len(ix)>=2 for ix in indices])
    used = [ix for ix, keep in zip(indices, available, strict=True) if keep]
    groups = np.asarray([meta[ix[0]]["TreeID"] for ix in used], dtype=np.int64)
    tree_ids = np.unique(groups)
    overall = [{"trajectory_id":tid, "embedding_count":len(ix),
                "snapshots":[meta[i]["snapshot"] for i in ix],
                "tree_id":meta[ix[0]]["TreeID"]}
               for tid,ix in zip(ids, indices, strict=True)]
    s = {}
    with np.load(work/"embeddings.npz") as data:
        assert all(len(set(tile)) == 8 for tile in data["noise_tile"])
        for key in ("realistic", "frozen", "fixed_geometry"):
            s[key] = slopes(data[key].astype(np.float64), used, times)
    s["residual"] = s["realistic"] - s["frozen"]
    halves = [((0,*other),tuple(j for j in range(8) if j not in (0,*other)))
              for other in combinations(range(1,8),3)]
    results, scores = quantify(s,groups,halves)
    for key,a in scores.items():
        med = np.median(a,axis=0)
        for j,i in enumerate(np.flatnonzero(available)):
            overall[i][key] = float(med[j])
            overall[i][key+"_min"] = float(a[:,j].min())
            overall[i][key+"_max"] = float(a[:,j].max())
        for i in np.flatnonzero(~available):
            overall[i].update({key:None,key+"_min":None,key+"_max":None})

    # The control uses the snapshot-91 image by construction. Check earlier epochs
    # separately to see whether convergence toward that anchor drives the result.
    early = [np.asarray([i for i in ix if meta[i]["snapshot"]<91]) for ix in used]
    early = [ix for ix in early if len(ix)>=2]
    early_groups = np.asarray([meta[ix[0]]["TreeID"] for ix in early], dtype=np.int64)
    with np.load(work/"embeddings.npz") as data:
        early_slopes = {key:slopes(data[key].astype(np.float64),early,times)
                        for key in ("realistic","frozen","fixed_geometry")}
    early_slopes["residual"] = early_slopes["realistic"]-early_slopes["frozen"]
    early_results,_ = quantify(early_slopes,early_groups,halves)
    out = dict(excluding_snapshot_91=dict(measurable=len(early), independent_tree_ids=len(np.unique(early_groups)),
                                         conditions=early_results, evolving_vs_fixed_consensus=compare_consensus(early_slopes,early_groups,halves)),
               epochs=len(meta), galaxies=len(ids), measurable=int(available.sum()),
               independent_tree_ids=len(tree_ids), sky_splits=len(halves),
               conditions=results, evolving_vs_fixed_consensus=compare_consensus(s,groups,halves), families=overall)
    table(work/"common_time_direction.parquet",overall)
    write_json(work/"common_time_direction.json",out)
    plot(work,overall,results)
    print({k:v for k,v in out.items() if k!="families"})


def plot(work, rows, results):
    fig, axes = plt.subplots(1,4,figsize=(14,9),sharey=True)
    fig.subplots_adjust(left=.17,right=.98,top=.829,bottom=.13,wspace=.15)
    fig.suptitle("Do 20 galaxies point in the same direction through time?",
                 x=.025,y=.975,ha="left",fontsize=22,fontweight="bold")
    fig.text(.025,.929,"AstroPT-89M · all 75 available epochs · slopes measured in 768 dimensions",
             color="#45566c",fontsize=11)
    positions = np.arange(len(rows))
    for j,(ax,(key,(label,color))) in enumerate(zip(axes, CONDITIONS.items(), strict=True)):
        valid = np.asarray([r[key] is not None for r in rows])
        values = np.asarray([r[key] for r in rows if r[key] is not None])
        lo = np.asarray([r[key+"_min"] for r in rows if r[key] is not None])
        hi = np.asarray([r[key+"_max"] for r in rows if r[key] is not None])
        ax.axvline(0,color="#8c9aa8",lw=1)
        ax.hlines(positions[valid],lo,hi,color=color,alpha=.32,lw=1.2)
        ax.scatter(values,positions[valid],color=color,s=24,zorder=3)
        for i in positions[~valid]:
            ax.text(0,i,"one epoch",color="#7a8189",ha="center",va="center",fontsize=8)
        ax.set(xlim=(-1.02,1.02),xticks=(-1,-.5,0,.5,1),ylim=(-.6,len(rows)-.4))
        ax.grid(axis="y",alpha=.12)
        ax.set_title(f"{label}\n{results[key]['positive_families']}/19 align positively",
                     fontsize=10,color=color,pad=9)
        if j==0:
            ax.set_yticks(positions,[f'{r["trajectory_id"].split(":")[-1]}   ({r["embedding_count"]})' for r in rows],
                          fontsize=9)
            ax.set_ylabel("Descendant Subfind ID (epochs)",labelpad=11)
        else:
            ax.tick_params(axis="y",left=False)
    axes[0].invert_yaxis()
    fig.supxlabel("Cosine to a time direction estimated from other merger trees", y=.07,fontsize=11)
    fig.text(.025,.025,"Dots show medians. Lines show the range across 35 splits of the sky draws. Zero indicates perpendicular directions.",
             fontsize=9,color="#45566c")
    fig.savefig(work/"common_time_direction.png",dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work",type=Path,default=Path("data/phase2/astropt-89m"))
    run(cli.parse_args().work)
