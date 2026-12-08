# Phase I dataset report

Updated 2026-12-03. The live TNG50-1 smoke and pilot builds passed validation. The pilot comprises 20 deterministic snapshot-91 descendant histories, four targeted image snapshots (72, 78, 84 and 91), and physical metadata at every available epoch in 72–91. The smoke histories are included in the pilot. The data use idealized SKIRT FITS in simulation-box view `v3`.

| Production metric | Smoke | Pilot |
| --- | ---: | ---: |
| Snapshot-91 Subfind entries evaluated | 5,793,925 | 5,793,925 |
| Eligible snapshot-91 descendants | 3,047 | 3,047 |
| Descendants sampled | 2 | 20 |
| Verified main progenitor branches | 2 | 20 |
| Verified full SubLink trees | 2 | 20 |
| Trajectories with at least two verified image epochs | 2 | 19 |
| Complete trajectories at all four requested image epochs | 2 | 18 |
| Complete 20-snapshot physical histories | 2 | 20 |
| Unique galaxy-snapshot physical records | 40 | 400 |
| Verified native FITS files | 8 | 75 |
| Verified band images per filter in view v3 | 8 | 75 |
| Total verified band images | 56 | 525 |
| Requested progenitor images absent from the official inventory | 0 | 5 |
| Failed image downloads | 0 | 0 |
| Original FITS bytes | 237,565,440 | 2,097,607,680 |
| Validation errors / warnings | 0 / 0 | 0 / 0 |

The seven filters are CLAUDS u, HSC g/r/i/z/y, and CFHT MegaCam r. The shared workspace data directory consumed approximately **4.68 GB** at the end of the pilot, including tables, catalogue subsets, checksums, original trees, duplicate-version derived artifacts from the smoke mapping refinements, and quality-control plots. The pilot's referenced products include 2.10 GB of raw FITS, 0.92 GB of native science NPZ arrays, 0.61 GB of controlled physical-aperture arrays, and 0.44 GB of original merger trees. About 24.9 GiB remained free. The workspace retained its data across the conversation and across independent processes. Persistence after shutting down or replacing the Cloud machine was unverified.

Both stages were rerun with identical Parquet SHA-256s and zero bytes transferred. The pilot's initial completed invocation transferred 2,373,539,665 bytes after prior authenticated work had populated shared caches. Eleven automated tests passed. Manual QC reviewed both smoke trajectories and representative pilot contact sheets. The 75 science FITS passed checksum, image-band, finite-pixel, geometry, and identity checks. Inclination, azimuth and roll agree across the audited v3 files. The independent catalogue audit found no mismatches. All 400 physical records have values for the requested physical properties represented in the schema.

## Coverage and selection effects

The official TNG50-1 v3 idealized inventory contains 58,737 records across 20 snapshots. Of the 5,793,925 snapshot-91 objects evaluated, 1,258 failed the cosmological-origin quality flag and another 5,789,620 fell below the (10^9 M_\odot) stellar mass threshold. The remaining 3,047 were all listed. The pilot drew 20 from this set using the recorded seed before checking progenitor availability.

| Requested epoch | Exact redshift | Listed and downloaded | Unlisted |
| --- | ---: | ---: | ---: |
| 72 | 0.399927 | 18 | 2 |
| 78 | 0.297717 | 18 | 2 |
| 84 | 0.197284 | 19 | 1 |
| 91 | 0.099402 | 20 | 0 |

Across all 400 physical nodes, 378 (94.5%) have an official v3 listing. All 22 unlisted nodes fall below the stellar-mass threshold. Two trajectories are incomplete: one has two requested images and the other has one. Both retain their full physical histories. Requiring all four images would remove 10% of the histories and increase the median stellar mass across retained physical rows from 5.05 to 6.66 × 10⁹ solar masses in this pilot. This measures selection within the descendant-anchored sample. Quantifying survivorship relative to galaxies independently selected at earlier epochs would require an additional sampling design.

The 400 rows include 237 central and 163 satellite measurements, and the sampled descendants split evenly between centrals and satellites. Stellar masses span 0.82–68.08 × 10⁹ solar masses. Median SFR is 0.283 solar masses per year and median sSFR is (8.59\times10^{-11}\,\mathrm{yr}^{-1}). The 38 zero-SFR records remain exact zero. Distributions, quantiles, missingness, and per-snapshot counts are in the machine-readable report.

Split assignment groups by simulation-qualified `TreeID` and shared nodes. This small pilot yielded 6 train, 12 validation, and 2 test trajectories. Twelve histories share a source tree and remain in the same split. This protects lineage integrity and leaves the pilot unsuitable for balanced model evaluation.

## Resource estimate for the main collection

Pilot FITS ranged from 7.0 to 105.1 MB with a median of 17.6 MB and mean of 28.0 MB. The median recorded single-stream throughput, including integrity checking, was 1.92 MB/s across the 75 files. A 559 GB raw transfer at that single-stream rate takes about 81 hours, before request and metadata overhead. Parallel throughput depends on the source service.

| Scenario at the measured mean and complete coverage | FITS | Raw |
| --- | ---: | ---: |
| 1,000 histories × 4 snaps × 1 view × 1 product | 4,000 | 112 GB |
| 1,000 histories × 20 snaps × 1 view × 1 product | 20,000 | 559 GB |
| 5,000 histories × 20 snaps × 1 view × 1 product | 100,000 | 2.80 TB |

Extrapolating the observed native, controlled, RGB, and tree overhead as well gives approximately **0.99 TB** for 1,000 fully covered histories over 20 epochs before free-space reserve. The broadest case of four views and two products needs separate pilot measurements because their formats, compression and native sizes differ. Main collection requires approved persistent capacity and transfer scope. No new storage or paid compute was provisioned.

## Phase II readiness

The pilot is ready to exercise offline loaders and image-preprocessing choices. **It is insufficient for formal Phase II experiments.** The main sample still needs capacity and approval. The fixed 40 kpc apertures are fully covered, but all 75 survey-scale 512×512 RGB stamps have partial native footprint coverage. Coverage ranges from 0.45% to 58.06%, with a median of 3.34%; per-pixel masks are available. Phase II needs a defined footprint or alternative image geometry, and enough independent tree groups for usable splits. Observer-frame dimming, changing rest-frame wavelengths, variable native FoV, HSC–DESI filter differences, and absent DESI seeing/noise all remain relevant. This work performed no AstroPT inference or training.

- [Pilot statistics](../data/manifests/pilot/summary.json) · [Validation](../data/manifests/pilot/validation.json) · [Lineage splits](../data/manifests/pilot/splits.parquet)
- [Complete trajectory contact sheet](../data/manifests/pilot/quality_control/TNG50-1_91_13_physical_contact.png) · [Incomplete trajectory contact sheet](../data/manifests/pilot/quality_control/TNG50-1_91_686931_physical_contact.png) · [Physical history](../data/manifests/pilot/quality_control/TNG50-1_91_101487_physical.png)
- [Reproduction and extension commands](../README.md) · [Field definitions](../docs/dataset_schema.md) · [Research log](../docs/research_log.md)
