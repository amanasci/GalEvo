"""Compare AstroPT motion with fixed-galaxy controls and across independent skies."""
import argparse
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from galaxy_evolution.io import rows, table, write_json


def cosine(a, b):
    denom = np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1)
    return np.divide(np.sum(a*b, axis=-1), denom, out=np.full(denom.shape, np.nan), where=denom > 0)


def run(work, example):
    meta = rows(work/"epochs.parquet")
    with np.load(work/"embeddings.npz") as e:
        evolving, frozen = e["realistic"], e["frozen"]
        sky_ids = e["noise_tile"]
    tracks = {}
    for i, m in enumerate(meta):
        tracks.setdefault(m["trajectory_id"], []).append(i)
    pairs = [(a, b) for track in tracks.values()
             for a, b in zip(sorted(track, key=lambda i: meta[i]["snapshot"])[:-1],
                             sorted(track, key=lambda i: meta[i]["snapshot"])[1:])]
    lo, hi = np.array(pairs).T
    assert all(len(set(x)) == 8 for x in sky_ids)
    assert len(pairs) == 55 and len(tracks) == 20
    split = [evolving[:,:4].mean(1), evolving[:,4:].mean(1)]
    control = [frozen[:,:4].mean(1), frozen[:,4:].mean(1)]
    first = np.stack([x[hi]-x[lo] for x in split])
    held = np.stack([x[hi]-x[lo] for x in control])
    residual = first-held
    agree = {
        "evolving_split_half": cosine(*first),
        "fixed_split_half": cosine(*held),
        "residual_split_half": cosine(*residual),
        "evolving_fixed_cross_half": (cosine(first[0],held[1])+cosine(first[1],held[0]))/2,
        "evolving_fixed_all_skies": cosine(first.mean(0),held.mean(0)),
    }
    all_rows = []
    for j, (a, b) in enumerate(pairs):
        all_rows.append(dict(trajectory_id=meta[a]["trajectory_id"], from_snapshot=meta[a]["snapshot"],
                   to_snapshot=meta[b]["snapshot"], tree_id=meta[a]["TreeID"], **{
                       k: float(values[j]) if np.isfinite(values[j]) else None
                       for k, values in agree.items()}))
    table(work/"trajectory_directions.parquet", all_rows)
    same_epoch = []
    for i, j in combinations(range(len(pairs)), 2):
        a, b = all_rows[i], all_rows[j]
        if (a["from_snapshot"],a["to_snapshot"]) != (b["from_snapshot"],b["to_snapshot"]):
            continue
        if a["tree_id"] == b["tree_id"]:
            continue
        same_epoch.append((i,j))
    p,q = np.array(same_epoch).T
    def cross(x):
        return float(np.nanmedian((cosine(x[0,p],x[1,q])+cosine(x[1,p],x[0,q]))/2))
    results = {"steps":len(pairs), "cross_tree_same_interval_pairs":len(same_epoch),
               "step_median_cosines":{key:float(np.nanmedian(val)) for key,val in agree.items()},
               "cross_tree_median_cosines":{"evolving":cross(first),"fixed":cross(held),"residual":cross(residual)}}
    # There are 35 unordered partitions into groups of four distinct sky draws.
    profiles = []
    for others in combinations(range(1, 8), 3):
        a = np.asarray((0, *others))
        b = np.setdiff1d(np.arange(8), a)
        ev_a = evolving[hi][:,a].mean(1) - evolving[lo][:,a].mean(1)
        ev_b = evolving[hi][:,b].mean(1) - evolving[lo][:,b].mean(1)
        co_a = frozen[hi][:,a].mean(1) - frozen[lo][:,a].mean(1)
        co_b = frozen[hi][:,b].mean(1) - frozen[lo][:,b].mean(1)
        re_a, re_b = ev_a-co_a, ev_b-co_b
        profiles.append([
            np.nanmedian(cosine(ev_a,ev_b)),
            np.nanmedian(cosine(co_a,co_b)),
            np.nanmedian(cosine(re_a,re_b)),
            np.nanmedian((cosine(re_a[p],re_b[q])+cosine(re_b[p],re_a[q]))/2),
        ])
    results["sky_split_sensitivity_min_median_max"] = dict(zip(
        ("evolving_within_step", "fixed_within_step", "residual_within_step", "residual_across_trees"),
        np.percentile(profiles, [0,50,100], axis=0).T.tolist(), strict=True))
    order = sorted(tracks[example],key=lambda i:meta[i]["snapshot"])
    results["example"] = {"trajectory":example,"epochs":[meta[i]["snapshot"] for i in order],
                          "steps":[r for r in all_rows if r["trajectory_id"] == example]}
    write_json(work/"trajectory_directions.json",results)

    with np.load(work/"pca_basis.npz") as pca:
        center, basis = pca["center"], pca["basis"]
    source = evolving.mean(1)
    observed = (source[order]-center) @ basis.T
    counter = (frozen.mean(1)[order]-center) @ basis.T
    sky = (evolving[order]-center) @ basis.T
    fig, ax = plt.subplots(figsize=(9,6))
    fig.subplots_adjust(left=.12,right=.95,bottom=.125,top=.82)
    fig.suptitle("One galaxy, two AstroPT trajectories",x=.12,ha="left",y=.96,fontsize=21,fontweight="bold")
    fig.text(.12,.885,f"{example}  ·  AstroPT-89M  ·  Legacy DR8-like observations",fontsize=10,color="#485c70")
    for cloud in sky:
        ax.scatter(*cloud.T,color="#327da4",alpha=.24,s=24)
    ax.plot(*counter.T,"--o",color="#a34b26",lw=1.7,markersize=5,label="Snapshot-91 galaxy, reobserved",zorder=2)
    ax.plot(*observed.T,"-o",color="#143f60",lw=2,markersize=6,label="Evolving galaxy, eight-sky mean",zorder=3)
    for offset,i,point in zip(((7,8),(8,-13),(7,8),(-26,-15)),order,observed,strict=True):
        ax.annotate(str(meta[i]["snapshot"]),point,xytext=offset,textcoords="offset points",
                    fontsize=9,weight="bold")
    ax.set(xlabel="PC1 of the pilot embeddings",ylabel="PC2 of the pilot embeddings")
    ax.grid(alpha=.23)
    ax.legend(loc="best",frameon=False)
    fig.text(.125,.025,"Faint dots show individual sky realizations. The two paths share the snapshot-91 input.",fontsize=9,color="#485c70")
    fig.savefig(work/"example_trajectory_controls.png",dpi=165)
    plt.close(fig)
    print(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,default=Path("data/phase2/astropt-89m"))
    parser.add_argument("--example",default="TNG50-1:91:13")
    args = parser.parse_args()
    run(args.work,args.example)
