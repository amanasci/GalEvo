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

## Completed collection and export

All **303 additional listed images** were downloaded, verified and rendered. The expanded run contains **378 Legacy-style JPEGs** at 512×512 pixels and 400 physical rows for 20 retained main-progenitor branches and full trees. All trajectories have at least two images. Eighteen have all 20, one has 11, and one has seven. The 22 unlisted entries have physical rows and null image references. The collected native data contain 378 planes in each of the seven available HSC, CLAUDS and MegaCam filters. The rendered data contain 378 float32 planes per g/r/z band at v3. [Render manifest](../data/manifests/pilot_all_snapshots/renders/dr8-south-hsc-grz/ed2f61304943d27b/images.parquet) · [Physical and collection statistics](../data/manifests/pilot_all_snapshots/summary.json)

| Storage | Measured GiB |
| --- | ---: |
| Raw FITS for all 378 images | 9.81 |
| Additional raw FITS | 7.85 |
| Additional collection derivatives | 5.75 |
| Full render export including JPEGs, flux and coverage | 1.09 |
| Total additional image products | 14.69 |
| Actual workspace use increase, including run metadata and temporary files | 14.82 |
| Available workspace space after completion | 7.82 |

The JPEG files alone occupy 49.56 MB. Source validation returned zero errors and warnings. Render validation checked 400 rows with zero errors. A second offline render verified and reused all 378 products, with an identical Parquet checksum. All 75 overlapping epochs have identical JPEG, flux and coverage checksums to the four-epoch pilot. [Independent verification](../data/manifests/pilot_all_snapshots/extension_verification.json) · [Source validation](../data/manifests/pilot_all_snapshots/validation.json) · [Render validation](../data/manifests/pilot_all_snapshots/renders/dr8-south-hsc-grz/ed2f61304943d27b/validation.json)

The median native galaxy footprint covers 3.13% of the full stamp and 50.02% of the central 128 pixels. The remainder of the image outside the PSF-weighted footprint is injected residual sky. The single-brick DR8 calibration and HSC-to-DECam passband approximation persist. The dataset is ready for controlled prototype tests. Evolutionary interpretation still requires controls for sky reuse, coverage, redshift, and the HSC-to-DECam difference. [Complete timeline for descendant 9](../data/manifests/pilot_all_snapshots/quality_control/legacy_trajectory_9.png) · [Incomplete timeline for descendant 686931](../data/manifests/pilot_all_snapshots/quality_control/legacy_trajectory_686931.png)

## Reproduce or resume

```sh
galaxy-evolution catalogue --config configs/pilot_all_snapshots.yaml
galaxy-evolution build --config configs/pilot_all_snapshots.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution validate --run pilot_all_snapshots
galaxy-evolution render --run pilot_all_snapshots --previews
galaxy-evolution validate-render --manifest PATH_PRINTED_BY_RENDER
```
