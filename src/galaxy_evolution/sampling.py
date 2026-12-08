import hashlib
import math

from .merger_trees import trajectory_id
from .metadata import MASS_FACTOR
from .tng_client import SIMULATIONS


def score(seed, value):
    return int.from_bytes(hashlib.sha256(f"{seed}:{value}".encode()).digest(), "big")


def plan_sample(sim, mass, flags, inventory, targets, count, seed, explicit=()):
    if len(mass) != len(flags):
        raise ValueError("Candidate catalogue lengths disagree")
    if any(not 0 <= int(identifier) < len(mass) for identifier in explicit):
        raise ValueError("Smoke descendant is outside the group catalogue")
    listed = {key[2] for key in inventory if key[:2] == (sim, 91) and key[3:] in targets}
    if any(not 0 <= identifier < len(mass) for identifier in listed):
        raise ValueError("Inventory descendant is outside the source group catalogue")
    eligible = {identifier for identifier in listed if int(flags[identifier]) == 1
                and math.isfinite(float(mass[identifier]))
                and float(mass[identifier]) * MASS_FACTOR >= SIMULATIONS[sim]}
    if not set(explicit) <= eligible:
        raise ValueError("Explicit descendant is outside the documented sample")
    ranked = sorted(eligible, key=lambda identifier: score(seed, trajectory_id(sim, 91, identifier)))
    selected = set(explicit) if explicit else set(ranked[:count])

    def candidate(subfind):
        tid = trajectory_id(sim, 91, subfind)
        stellar = float(mass[subfind]) * MASS_FACTOR
        flag = int(flags[subfind])
        if flag != 1:
            reason = "quality_flag"
        elif not math.isfinite(stellar):
            reason = "invalid_stellar_mass"
        elif stellar < SIMULATIONS[sim]:
            reason = "stellar_mass_threshold"
        elif subfind not in listed:
            reason = "descendant_image_unlisted"
        elif subfind in selected:
            reason = "selected"
        else:
            reason = "eligible_not_sampled"
        return dict(simulation=sim, descendant_snapshot=91, descendant_subfind=subfind,
                    trajectory_id=tid, stellar_mass_msun=stellar if math.isfinite(stellar) else None,
                    SubhaloFlag=flag, descendant_image_listed=subfind in listed,
                    selected=subfind in selected, reason=reason, seed=seed)

    return (candidate(subfind) for subfind in range(len(mass))), [
        candidate(identifier) for identifier in sorted(selected)
    ]


def sample(*args, **kwargs):
    candidates, _ = plan_sample(*args, **kwargs)
    return list(candidates)


def splits(histories, seed, tree_nodes=()):
    # TreeID catches secondary branches. Explicit node checks also catch inconsistent tree labels.
    parents = {}
    owners = {}

    def root(key):
        while parents[key] != key:
            parents[key] = parents[parents[key]]
            key = parents[key]
        return key

    for row in (*histories, *tree_nodes):
        tid = row["trajectory_id"]
        parents.setdefault(tid, tid)
        keys = [(row["simulation"], "node", row["snapshot"], row["subfind"]),
                (row["simulation"], "tree", row["TreeID"])]
        for key in keys:
            left, right = sorted((root(tid), root(owners.setdefault(key, tid))))
            parents[right] = left
    groups = {}
    for row in histories:
        tid = row["trajectory_id"]
        group_key = (row["simulation"], row["TreeID"])
        groups.setdefault(root(tid), set()).add(group_key)
    output = []
    for tid in sorted(parents):
        members = groups[root(tid)]
        sim, tree = min(members)
        bucket = score(seed, f"{sim}:{tree}") % 100
        split = "train" if bucket < 80 else ("validation" if bucket < 90 else "test")
        output.append(dict(trajectory_id=tid, split=split, group=f"{sim}:{tree}", seed=seed))
    return output
