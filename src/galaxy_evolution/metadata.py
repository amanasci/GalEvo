import math

import numpy as np
from astropy.cosmology import FlatLambdaCDM

H = 0.6774
MASS_FACTOR = 1e10 / H
COSMOLOGY = FlatLambdaCDM(H0=100 * H, Om0=0.3089, Ob0=0.0486, Tcmb0=0)
FIELDS = ("SubhaloMassType", "SubhaloMass", "SubhaloSFR", "SubhaloHalfmassRadType",
          "SubhaloStarMetallicity", "SubhaloGasMetallicity", "SubhaloBHMass",
          "SubhaloBHMdot", "Group_M_Crit200", "SubhaloGrNr", "SubhaloPos",
          "SubhaloVel", "SubhaloFlag")
PILOT_REDSHIFTS = {72: .4, 78: .3, 84: .2, 91: .1}


def time_metadata(snapshot, z):
    if not math.isfinite(z) or not 0 <= z <= 1:
        raise ValueError("Invalid source redshift")
    if snapshot in PILOT_REDSHIFTS and abs(PILOT_REDSHIFTS[snapshot] - z) > 0.005:
        raise ValueError("Snapshot redshift disagrees with official table")
    return dict(redshift=z, scale_factor=1 / (1 + z),
                cosmic_time_gyr=float(COSMOLOGY.age(z).value),
                lookback_time_gyr=float(COSMOLOGY.lookback_time(z).value))


def clean(value):
    if value is None:
        return None
    if isinstance(value, (list, tuple)):
        return [clean(entry) for entry in value]
    return value if math.isfinite(value) else None


def scaled(value, factor):
    if isinstance(value, list):
        return [scaled(entry, factor) for entry in value]
    return None if value is None else value * factor


def compare_fields(tree, catalogue):
    return [field for field in FIELDS if field in tree and field in catalogue
            and not np.allclose(tree[field], catalogue[field], rtol=2e-5, atol=1e-8,
                                equal_nan=True)]


def physical(node, snapshot, z, group=None):
    raw = {field: clean(node.get(field)) for field in FIELDS}
    if raw["SubhaloFlag"] is not None:
        raw["SubhaloFlag"] = int(raw["SubhaloFlag"])
    clock = time_metadata(snapshot, z)
    types = raw["SubhaloMassType"]
    radii = raw["SubhaloHalfmassRadType"]
    group_id = raw["SubhaloGrNr"]
    mass = scaled(types[4], MASS_FACTOR) if types is not None else None
    sfr = raw["SubhaloSFR"]
    members = None if group is None else group.get("GroupFirstSub")
    group_total = None if group is None else clean(group.get("GroupMass"))
    m200 = raw["Group_M_Crit200"] if group is None else clean(group.get("Group_M_Crit200", raw["Group_M_Crit200"]))
    a = clock["scale_factor"]
    return {
        **clock, **raw, "GroupFirstSub": members, "GroupMass": group_total,
        "stellar_mass_msun": mass,
        "gas_mass_msun": scaled(types[0], MASS_FACTOR) if types is not None else None,
        "dm_mass_msun": scaled(types[1], MASS_FACTOR) if types is not None else None,
        "bound_mass_msun": scaled(raw["SubhaloMass"], MASS_FACTOR),
        "sfr_msun_yr": sfr, "ssfr_yr_inv": sfr / mass if sfr is not None and mass and mass > 0 else None,
        "stellar_halfmass_kpc": scaled(radii[4], a / H) if radii is not None else None,
        "gas_halfmass_kpc": scaled(radii[0], a / H) if radii is not None else None,
        "stellar_metal_fraction": raw["SubhaloStarMetallicity"],
        "gas_metal_fraction": raw["SubhaloGasMetallicity"],
        "bh_mass_msun": scaled(raw["SubhaloBHMass"], MASS_FACTOR),
        "bh_accretion_msun_yr": scaled(raw["SubhaloBHMdot"], 10 / .978),
        "halo_m200c_msun": scaled(m200, MASS_FACTOR),
        "halo_fof_mass_msun": scaled(group_total, MASS_FACTOR),
        "fof_id": group_id, "is_central": None if members is None else members == node["SubfindID"],
        "position_comoving_kpc": scaled(raw["SubhaloPos"], 1 / H),
        "position_physical_kpc": scaled(raw["SubhaloPos"], a / H),
        "velocity_km_s": raw["SubhaloVel"], "subhalo_quality_flag": raw["SubhaloFlag"],
    }
