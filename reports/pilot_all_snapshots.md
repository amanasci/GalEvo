# TNG50-1 pilot across snapshots 72–91

The extension uses the same 20 descendants, the same official idealized HSC product and camera v3. The lineage manifest has 400 galaxy–snapshot rows connected through the original SubLink main progenitor branches. Its node identities match the original pilot exactly. [Run configuration](../configs/pilot_all_snapshots.yaml) · [Physical history](../data/manifests/pilot_all_snapshots/history.parquet)

## Preflight

The official cached inventory lists 378 of the 400 requested images. Seventy-five were already verified in the original run, with 303 additional FITS to download. The 22 unlisted epochs are all in two lineages. Descendant 686931 is listed at snapshots 85–91, and 703921 at snapshots 81–91. Both have physical history at every snapshot in the window. Eighteen descendants are listed at all 20 snapshots. [Availability map](../data/manifests/pilot_all_snapshots/quality_control/availability_preflight.png) · [Availability manifest](../data/manifests/pilot_all_snapshots/availability.parquet)

| Additional storage estimated from the original pilot | GiB |
| --- | ---: |
| 303 raw FITS | 7.89 |
| Native arrays, fixed-physical-aperture arrays, preliminary RGB and provenance | 5.75 |
| Separate Legacy-style export of all 378 listed epochs | 1.09 |
| Total before run manifests and temporary files | 14.73 |

The workspace had 22.64 GiB free at preflight. The collection retains a 3 GiB free-space reserve and uses a 12 GiB transfer ceiling per invocation. [Preflight measurements](../data/manifests/pilot_all_snapshots/preflight.json)
