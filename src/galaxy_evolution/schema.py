import pyarrow as pa

from .merger_trees import TREE_FIELDS
from .metadata import FIELDS

TEXT = pa.string()
INT = pa.int64()
FLOAT = pa.float64()
BOOL = pa.bool_()


def schema(**fields):
    return pa.schema(list(fields.items()))


TRAJECTORY = dict(simulation=TEXT, trajectory_id=TEXT, descendant_snapshot=INT,
                  descendant_subfind=INT)
NODE = dict(simulation=TEXT, snapshot=INT, subfind=INT)
PRODUCT = dict(product=TEXT, view=TEXT, source_url=TEXT)
CANDIDATES = schema(**TRAJECTORY, stellar_mass_msun=FLOAT, SubhaloFlag=INT,
                    descendant_image_listed=BOOL, selected=BOOL, reason=TEXT, seed=INT)
INVENTORY = schema(**NODE, **PRODUCT)
TREE = schema(trajectory_id=TEXT, mpb_status=TEXT, mpb_path=TEXT, full_status=TEXT, full_path=TEXT)
LINEAGE = schema(trajectory_id=TEXT, **NODE, TreeID=INT)
SPLIT = schema(trajectory_id=TEXT, split=TEXT, group=TEXT, seed=INT)
AVAILABLE = dict(**NODE, trajectory_id=TEXT, **PRODUCT, redshift=FLOAT, image_listed=BOOL,
                 requested=BOOL)
AVAILABILITY = schema(**AVAILABLE)
IMAGES = schema(**AVAILABLE, download_status=TEXT, validation_status=TEXT, raw_path=TEXT,
                bytes=INT, sha256=TEXT, layout_path=TEXT, scientific_path=TEXT, rgb_path=TEXT,
                coverage_path=TEXT, controlled_path=TEXT, image_metadata=TEXT, rgb_status=TEXT,
                controlled_status=TEXT, qc_flags=pa.list_(TEXT))

VECTORS = {"SubhaloMassType", "SubhaloHalfmassRadType", "SubhaloPos", "SubhaloVel"}
RAW_INTS = {"SubhaloGrNr", "SubhaloFlag"}
DERIVED_SCALAR = (
    "redshift", "scale_factor", "cosmic_time_gyr", "lookback_time_gyr",
    "stellar_mass_msun", "gas_mass_msun", "dm_mass_msun", "bound_mass_msun",
    "sfr_msun_yr", "ssfr_yr_inv", "stellar_halfmass_kpc", "gas_halfmass_kpc",
    "stellar_metal_fraction", "gas_metal_fraction", "bh_mass_msun", "bh_accretion_msun_yr",
    "halo_m200c_msun", "halo_fof_mass_msun", "GroupMass",
)
HISTORY = schema(
    **TRAJECTORY, snapshot=INT, subfind=INT,
    **{field: FLOAT if field == "MassHistory" else INT for field in TREE_FIELDS},
    **{field: pa.list_(FLOAT) if field in VECTORS else INT if field in RAW_INTS else FLOAT
       for field in FIELDS},
    **dict.fromkeys(DERIVED_SCALAR, FLOAT),
    GroupFirstSub=INT, fof_id=INT, is_central=BOOL, subhalo_quality_flag=INT,
    position_comoving_kpc=pa.list_(FLOAT), position_physical_kpc=pa.list_(FLOAT),
    velocity_km_s=pa.list_(FLOAT), metadata_flags=pa.list_(TEXT),
    audit_mismatch_fields=pa.list_(TEXT), below_catalogue_criteria=pa.list_(TEXT),
)
