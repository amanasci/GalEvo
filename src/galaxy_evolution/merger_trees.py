import h5py
import numpy as np

TREE_FIELDS = (
    "SnapNum", "SubfindID", "SubhaloID", "TreeID", "FirstProgenitorID",
    "DescendantID", "NextProgenitorID", "LastProgenitorID",
    "MainLeafProgenitorID", "RootDescendantID", "SubhaloIDRaw", "MassHistory",
)
REQUIRED = TREE_FIELDS[:6]


def trajectory_id(sim, snapshot, subfind):
    return f"{sim}:{snapshot}:{subfind}"


def read_mpb(path, snapshot, subfind, extra_fields=()):
    with h5py.File(path, "r") as hdf:
        values = {field: hdf[field][...] for field in (*TREE_FIELDS, *extra_fields) if field in hdf}
    if any(field not in values or values[field].ndim != 1 or
           values[field].dtype.kind not in "iu" for field in REQUIRED):
        raise ValueError("Missing or malformed SubLink identifiers")
    size = len(values["SnapNum"])
    if not size or any(value.ndim == 0 or len(value) != size for value in values.values()):
        raise ValueError("Misaligned SubLink columns")
    identifiers = values["SubhaloID"]
    if len(set(identifiers)) != size or len(set(values["TreeID"])) != 1:
        raise ValueError("Duplicate SubLink IDs or mixed tree IDs")
    heads = np.flatnonzero((values["SnapNum"] == snapshot) & (values["SubfindID"] == subfind))
    if len(heads) != 1 or max(values["SnapNum"]) != snapshot:
        raise ValueError("Wrong MPB anchor")
    index_by_id = {int(identifier): index for index, identifier in enumerate(identifiers)}
    index = int(heads[0])
    chain = []
    while True:
        row = {field: data[index].tolist() for field, data in values.items()}
        if row["SubfindID"] < 0 or not 0 <= row["SnapNum"] <= 99:
            raise ValueError("Invalid snapshot-specific identifier")
        if ("SubhaloIDRaw" in row
                and row["SubhaloIDRaw"] != row["SnapNum"] * 10**12 + row["SubfindID"]):
            raise ValueError("SubLink raw identifier mismatch")
        chain.append(row)
        predecessor = row["FirstProgenitorID"]
        if predecessor == -1:
            break
        index = index_by_id.get(predecessor)
        if index is None:
            raise ValueError("Missing linked MPB predecessor")
        if values["SnapNum"][index] >= row["SnapNum"]:
            raise ValueError("Nonchronological progenitor link")
        if values["DescendantID"][index] != row["SubhaloID"]:
            raise ValueError("Nonreciprocal MPB link")
    if len(chain) != size:
        raise ValueError("Disconnected nodes in MPB")
    if ("MainLeafProgenitorID" in chain[0]
            and chain[0]["MainLeafProgenitorID"] != chain[-1]["SubhaloID"]):
        raise ValueError("MPB leaf mismatch")
    return list(reversed(chain))
