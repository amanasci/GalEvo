# Dataset schema

`GALAXY_DATA_ROOT` holds the shared cache and data. Per-run tables live in `manifests/<run>/`. The public join key is `(simulation, snapshot, subfind)`. Image products add `(product, view)`. A trajectory ID is `simulation:91:descendant_subfind`. All snapshots belonging to an anchored MPB are kept in the original tree. Physical rows cover every available MPB node in 72–91. Absent tree nodes have no fabricated physical rows. Requested image records exist for all window nodes and configured product/view combinations, including unlisted and unrequested images.

| Artifact | Grain and purpose |
| --- | --- |
| `inventory.parquet` | Official inventory URL per simulation, snapshot, Subfind ID, view and product |
| `candidates.parquet` | Every snapshot-91 catalogue object, source quality flag, stellar mass, sample seed, selection status and exclusion reason |
| `trees.parquet` | MPB and full HDF5 paths and retrieval status per trajectory |
| `lineage_nodes.parquet` | All MPB nodes, including those outside 72–91, used to audit splitting |
| `history.parquet` | Original fields, physical columns, flags and API comparison result for each MPB node in the window |
| `availability.parquet` | Source listing and download intent prior to binary image transfer |
| `images.parquet` | Raw SHA-256, byte count, paths, status, flags and JSON per-band metadata |
| `splits.parquet` | Deterministic stable hash of simulation-qualified `TreeID`, grouped with any explicitly shared nodes |
| `manifests/downloads/*.json` | Persistent transfer receipts with URL, byte count, checksum and final HTTP/error state |
| `config.json`, `fits_mapping.json` | Per-run settings, source layout and band selectors |
| `summary.json`, `validation.json`, `quality_control/` | Run-specific evidence and previews |

## Physical fields and conversions

Fields use the published SubLink and Subfind names. Original values and derived columns are both retained when available. JSON `info.json` responses are cached for group lookups, missing fields, and spot checks. False denotes satellite and null denotes unknown for `is_central`.

| Original | Definition and derived units |
| --- | --- |
| `SnapNum`, `SubfindID`, `SubhaloID`, `SubhaloIDRaw`, `TreeID` | Snapshot, catalogue index, SubLink ID, composite raw ID and tree ID |
| `FirstProgenitorID`, `NextProgenitorID`, `DescendantID`, `MainLeafProgenitorID`, `LastProgenitorID`, `RootDescendantID` | SubLink pointers. Source sentinel `-1` means no neighbour of that type. |
| `MassHistory` | SubLink's integrated mass used to rank progenitors |
| `SubhaloMassType[4,0,1]` | Total bound stellar, gas and dark matter masses. The catalogue groups wind mass with gas for this field. Multiply by (10^{10}/h) for solar masses. |
| `SubhaloMass` | Total bound mass in all particle types, in the same units |
| `SubhaloSFR` | Instantaneous sum of bound gas-cell star formation rates in solar masses per year |
| `ssfr_yr_inv` | `SubhaloSFR` divided by total bound stellar mass, in inverse years. Zero is retained. Null for missing data or nonpositive mass. No stored logarithms. |
| `SubhaloHalfmassRadType[4,0]` | 3D half-mass radius for stars and gas. Multiply ckpc/h by (a/h) for physical kpc. |
| `SubhaloStarMetallicity`, `SubhaloGasMetallicity` | Mass-weighted metal fractions within twice the stellar half-mass radius. Dimensionless. |
| `SubhaloBHMass` | Sum of bound black hole masses. Same mass conversion as above. |
| `SubhaloBHMdot` | Instantaneous sum of black hole accretion rates. Multiply by (10/0.978) for solar masses per year because the source time unit is (0.978\,\mathrm{Gyr}/h). |
| `SubhaloGrNr`, `GroupFirstSub` | FoF ID and snapshot-specific first Subfind member. Equality of `SubfindID` and `GroupFirstSub` defines central. |
| `Group_M_Crit200`, `GroupMass` | Spherical-overdensity mass at 200× critical density and total FoF mass. Both use the same mass conversion. |
| `SubhaloPos` | Position of the most-bound particle in ckpc/h. Retain original, converted comoving kpc and physical kpc; periodic coordinates are not unwrapped. |
| `SubhaloVel` | Peculiar velocity vector in km/s, no scale factor conversion |
| `SubhaloFlag` | Subfind cosmological-origin flag. Live boolean values are encoded as 0/1 in Parquet. |
| Snapshot metadata `redshift` | Exact source redshift, scale factor, cosmic age and lookback time in Gyr |

A null can indicate a missing source measurement or a source request failure. `metadata_flags` distinguishes observed source failures, and `below_catalogue_criteria` identifies why a progenitor is known to lie outside the selection. `unavailable` is an HTTP 404/410 for a listed object and is cached. `inventory_unlisted` is inferred from inventory before download. `not_requested`, transient failures, and authentication failures have separate states. [TNG group and tree specifications](https://www.tng-project.org/data/docs/specifications/)

Each image row preserves its native units, validated band filters, header zeropoints if provided, pixel geometry, and optional camera orientation. The controlled derivative records its own unit, physical pixel scale, and FoV. Raw FITS contain ancillary HDUs and original coordinate metadata.

## Legacy rendering manifest

Each render profile writes `renders/<profile>/<config_id>/images.parquet` under the source run. One row represents one requested idealized image in one trajectory, identified by simulation, trajectory ID, snapshot, Subfind ID, view and product. Rows with `status=missing` retain a reason and physical metadata, with null product references. Rows with `status=error` represent attempted render failures. `history.parquet` retains the complete native and derived physical properties. The render table repeats commonly selected fields, including masses in solar masses, SFR in solar masses per year, sSFR in inverse years, and cosmic time in Gyr.

Each successful row includes the native science and original FITS checksums, the selected tile and the JPEG, flux, and coverage paths and checksums. Each path is relative to the data root. The compressed flux NPZ has `g`, `r`, and `z` arrays in nanomaggies per output pixel, including empirical additive sky. The coverage NPZ has `geometric` and `psf_g`, `psf_r`, and `psf_z` fractions in `[0, 1]`. All arrays are float32 and co-registered with the stored JPEG's top-first layout. `coverage_mean` averages `geometric` over the full cutout and `coverage_center_mean` uses its central 128×128 pixels. A coverage fraction measures input footprint support. It is independent of the sky residual and does not measure completeness of the galaxy's total flux.
