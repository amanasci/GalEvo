# IllustrisTNG to Legacy-like JPEGs

## Scope

The `galaxy-evolution` Python package and CLI collect TNG descendants, link the physical records and render Legacy-like RGB JPEGs from cached data. The first rendering milestone is implemented for the existing pilot. Rendering requires neither AstroPT nor a network connection when inputs are local. [Commands](../README.md#render-the-legacy-style-jpegs) · [Implementation record](research_log.md#2026-12-08--standalone-legacy-like-rendering-package)

## First-build decisions

Use the current **idealized TNG50-1 HSC g/r/z** flux as the photometry for the first build, with DR8 South observing effects and the verified AstroPT v1 JPEG format. Record these as separate provenance fields, for example `source_photometry=hsc_grz` and `observation_profile=legacy_dr8_south`. The residual HSC–DECam bandpass mismatch remains an identified approximation. Filter conversion and a particle-level re-render fall outside this first milestone.

Start with the cached view-v3 pilot. Its 75 available image epochs should produce one nominal JPEG each and one joined render-manifest row per output. The five unavailable requested epochs stay in the manifest with a reason and a link to their physical metadata. Define the PSF, sky-tile selection, chroma subsampling, color transform, pixel scale, and the exact 512-pixel geometry in a versioned profile. Drawing sky samples by a seed derived from the stable image ID and profile ensures the same output regardless of processing order. A paired control mode can override the seed to hold the observing conditions fixed across a lineage.

### Implementation sequence

| Order | Package work | Check before continuing |
| --- | --- | --- |
| 1. Standalone renderer | Extract reusable flux rendering, PSF convolution, sky injection and JPEG encoding from the AstroPT script. Use the full native image around the FITS reference pixel with enough margin for the PSF. Add a cache-only `render` command and a Python API. | Compare the rendered DR8 fixture against its released JPEG for orientation, channel mapping and codec settings. Verify flux conservation on test images with known flux and sufficient coverage. |
| 2. Build a full-size calibration | Use the cached DR8 South coadds, models, inverse variance and masks to extract co-located 512×512 sky residuals. Keep the current empirical g/r/z PSFs and measure noise statistics against held-out patches. Add another brick if the cached field yields too few usable sky tiles. | Compare held-out stellar profiles with convolved point sources. Check sky RMS, short-distance autocorrelation and cross-band covariance. The existing 128-pixel tile library serves the earlier experiment. The 512-pixel profile needs its own contiguous tiles. |
| 3. Export the pilot | Render all 75 available epochs. Write 512×512 JPEGs, masks, linear flux provenance and hashes. Decode the JPEG and use its central 128×128 pixels for the existing 64-token AstroPT evaluation. | Check all joins, explicitly record the five unavailable epochs, measure native coverage in the full and central footprints, and compare hashes across two offline runs. Publish a size and quality summary. |
| 4. Test extension | Add a planning path for explicit descendant IDs or a deterministic additional sample, followed by a bounded fetch and render. Reuse the official API cache and shared calibrations. | Preview coverage and transfer size for 20–50 additional galaxies, then run the extension within its approved budget. Record any scope changes for a larger run separately. |

For this milestone, retain the existing physical schema and join the render outputs to it. Put stellar mass, instantaneous SFR, derived sSFR, redshift, cosmic time, and lineage ID in the default user-facing export. The optional 100-Myr SFR supplement can be added after the first export with a separate timescale and field name. [Physical field definitions](dataset_schema.md)

## What already works

| Component | Verified state |
| --- | --- |
| TNG collection | Existing CLI has `inventory`, `catalogue`, `build`, `validate`, and `report`. It has authenticated API access, catalogue joins, SubLink branch checks, signed transfers without forwarding the key, budgeting, checksums, and a resumable cache. The runtime currently sees `TNG_API_KEY`. |
| Pilot dataset | TNG50-1, 20 descendants, 400 physical rows and 75 verified source FITS across four target image epochs. Raw FITS, original trees, calibrated arrays and manifests are present. Image gaps retain their physical rows. [Pilot report](../reports/dataset_summary.md) |
| Science image ingestion | FITS identity, units, physical WCS and the separate HSC r and MegaCam r channels were verified. The code already converts native AB surface brightness to linear flux, performs flux-conserving resampling, and records source coverage. [Preprocessing](preprocessing.md) |
| DR8 observing conditions | One south brick, `1501p020`, is cached with coadd science images, inverse variance, model, masks, seeing maps and the Tractor catalogue. Empirical g/r/z PSFs have FWHM 1.185″, 0.977″ and 0.811″. There are 541 jointly usable correlated 128-pixel residual sky tiles at that brick's depth. The seeing maps and empirical stacks have different widths, so they should be treated as distinct calibrations. [Calibration data](../data/phase2/dr8_calibration.json) |
| Rendering prototype | The AstroPT pilot script applies measured band PSFs in linear flux, draws a shared g/r/z sky tile, and applies the Legacy RGB transform and JPEG encoding. At present it is tied to the 128-pixel embedding experiment and does not export a durable batch JPEG dataset. [Pilot renderer](../scripts/phase2/run_astropt.py) |

Performance and capacity measurements are recorded separately. The collector has already run twice against the same data with identical manifest checksums and zero bytes transferred on the second pass. [Research log](research_log.md)

## Sources and product choice

- **Native inputs.** Use the official Bottrell SKIRT *Synthetic Stellar Light Images with HSC-SSP Realism*, idealized variant, for TNG50-1 and TNG100-1. It covers snapshots 72–91 and supplies HSC g/r/i/z/y in addition to other filters. Use the published inventory to determine exact availability. The catalogue thresholds are (10^9\,M_\odot) for TNG50-1 and (10^{10}\,M_\odot) for TNG100-1, with the TNG quality flag applied. Keep the TNG source PSF-free for the Legacy rendering. Use the survey-realistic HSC variant only in a separately identified product. [TNG specifications](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al.](https://arxiv.org/abs/2308.14793)
- **Lineage and catalogues.** Use the official single-object SubLink branch and group-catalogue API for targeted runs. The existing collector is the download layer. The official `illustris_python` library supplies a useful cross-check and a reader for already-local group catalogs and SubLink archives. [TNG Web API](https://www.tng-project.org/data/docs/api/) · [Official Python helper](https://github.com/illustristng/illustris_python) · [Official examples](https://www.tng-project.org/data/docs/scripts/)
- **Legacy calibration and benchmarks.** Start with DR8 South, which has DECam g/r/z imaging. DR8 North uses BASS g/r and MzLS z, so give it a separate calibration ID when adding it. Public brick products provide images, coadd inverse variance, maskbits, model images, per-pixel seeing summaries and Tractor catalogues. `psfsize` is a scalar FWHM map, so pair it with empirical star stacks or an independently validated coadd PSF model. `invvar` gives local noise variance information. Use joint three-band residual tiles to reproduce correlated sky noise. The official Obiwan project offers a future option for exposure-level injection and rerunning detection. [DR8 survey description](https://www.legacysurvey.org/dr8/description/) · [DR8 file products](https://www.legacysurvey.org/dr8/files/) · [Obiwan](https://github.com/legacysurvey/obiwan)
- **Closest filters.** Use HSC g/r/z as an explicitly named proxy for DECam g/r/z. Assign z to red, r to green and g to blue. Broadband images alone do not give exact DECam fluxes. Exact matching would require wavelength-resolved mock imagery at the desired epochs and the target response curves. The documented TNG50-SKIRT Atlas DR2 provides spectral cubes at (z=0). The longitudinal HSC catalogue is still the better source for the current histories. [TNG50-SKIRT Atlas](https://www.tng-project.org/data/docs/specifications/#sec5_7) · [Legacy RGB convention](https://www.legacysurvey.org/faq/)
- **Output geometry.** The AstroPT v1 training data used 512×512 source-centered g/r/z JPEGs at 0.262 arcsec/pixel. Use this as the default export profile. Keep central model crops configurable and derived from that profile. For physical controls, use a separately identified fixed-physical-aperture profile. [AstroPT paper, §2.2](https://arxiv.org/html/2405.14930#S2.SS2)

### AstroPT-89M v1 target

The checkpoint used in the pilot is the published 30,000-step AstroPT-89M v1 model. Its training data are source-centered DESI Legacy Imaging Surveys **DR8** g/r/z RGB JPEGs at 512×512 pixels and 0.262 arcsec/pixel. Use z → red, r → green and g → blue, with the DR8 cutout display transform. Exclude i from this profile. DR10 already incorporated i in its default DECam JPEG mapping and offers `ls-dr10-grz`. DR11 similarly offers `ls-dr11-grz`. For the v1 reference set, use the published DR8 JPEGs so coadd, passband, and noise characteristics match the training release. [AstroPT paper, §2.2](https://arxiv.org/html/2405.14930#S2.SS2) · [Original dataset card](https://huggingface.co/datasets/Smith42/galaxies) · [DR10](https://www.legacysurvey.org/dr10/description/) · [DR11](https://www.legacysurvey.org/dr11/description/)

Four original JPEGs from the published v1 test Parquet shard were checked directly. All were 512×512 RGB with 4:2:0 chroma subsampling and quantization tables matching Pillow quality 90. This confirms the encoder settings for the inspected examples. [Original v1 test shard](https://huggingface.co/datasets/Smith42/galaxies/blob/bdd1b063a9a22874a79a4363aa9fb6a2b356a4c2/data/test-00000-of-00002.parquet)

Save the full 512-pixel JPEG, then decode it for inference. Match the v1 training code's per-patch standardization and center-out spiral order for 16×16 RGB patches. For our published-paper-style embedding extraction, take the central 64 tokens, which correspond to 128×128 native pixels. Our pilot rendered a 128-pixel stamp directly at the same angular sampling. Keep that distinction in run provenance. Benchmark the finished mocks against the released held-out v1 images. [Training code](https://github.com/Smith42/astroPT/blob/9b4daa78b27c6c5ded86028837f958eeae1da6c3/src/train.py) · [Embedding extraction](https://github.com/Smith42/astroPT/blob/9b4daa78b27c6c5ded86028837f958eeae1da6c3/src/sample_embeddings.py)

### Live reference check

I retrieved a paired DR8 South JPEG and three-band FITS cutout at the official example coordinates RA 190.1086°, Dec 1.2005°. The request succeeded with a 512×512 RGB JPEG and an explicit FITS g/r/z axis at 0.262 arcsec/pixel. On this pair, the existing Legacy RGB mapping, vertical FITS-to-JPEG flip, and JPEG quality 90 reproduced the released JPEG with a mean absolute channel difference of about **0.001 on a 0–255 scale**. Without the vertical flip the mean difference was **39**. This is a practical regression fixture for the presentation layer. It measures the mapping on the same real Legacy flux arrays. Mock realism still needs independent calibration tests. [DR8 cutout API and example](https://www.legacysurvey.org/dr8/description/)

## Proposed user interface

Keep the existing installable package. Extend its CLI and expose the same functions in Python so notebooks can use the package without shelling out. The command names below are proposed.

```bash
galaxy-evolution plan --config survey_mocks.yaml --descendants descendants.csv
galaxy-evolution fetch --run batch50 --max-transfer-gib 8
galaxy-evolution render --run batch50 --profile dr8-south-hsc-grz
galaxy-evolution validate --run batch50
```

- `plan` takes source-qualified descendant IDs or a deterministic sample specification, resolves branches, previews available image epochs, and estimates bytes. Keep descendant cohorts, optional quality flags, and image completeness visible. Keep independently specified snapshot-ID pairs as an explicit input mode when a merger history is unnecessary.
- `fetch` uses the existing signed-transfer and receipt layer to acquire only planned inputs. Use a shared source cache keyed by simulation, snapshot, Subfind ID, product and camera. Allow a cap on bytes and parallelism. Resume checked work and surface missing or failed source files.
- `render` uses cached inputs, a versioned calibration, and deterministic seeds. It emits a named rendering profile that can be regenerated offline, independently of foundation-model inference.
- `validate` checks mapping and units, observational calibration, provenance, and complete or missing products. Preserve each run and reuse immutable sources across runs.

## Metadata and file model

Keep core metadata in Parquet. Use `(simulation, snapshot, subfind_id)` as the key for physical records, a separate stable lineage ID for track membership, and a separate rendering ID for camera, calibration, config and noise seed. This allows multiple mocks per physical state without row duplication, and makes the distinction between absent source measurements and missing rendered images explicit.

| Table or asset | Fields to retain |
| --- | --- |
| Physical epoch | Exact redshift, scale factor, cosmic and lookback time, raw source values and derived units. Default science fields include stellar/gas/dark-matter/total bound masses, host (M_{200c}), instantaneous SFR and derived sSFR, stellar and gas half-mass radii and metallicities, black hole mass/accretion, central/satellite status, FoF ID, position, velocity, and quality flags. [Existing field definitions](dataset_schema.md) |
| SFR and sSFR conventions | Use `SubhaloSFR` in solar masses per year and `SubhaloMassType[4]` converted from (10^{10}M_\odot/h) as defaults. Store sSFR as their ratio in yr⁻¹; preserve zeros and represent unknown values or nonpositive stellar mass with null. Optional aperture measurements use matching aperture bounds and separate names. The official supplementary catalogue also offers time-averaged SFR over 10, 50, 100, 200 and 1,000 Myr in specific apertures for selected subhalos. For galaxy-history work, the 100-Myr value is a useful optional alongside the instantaneous one. [TNG specifications and averaged SFR table](https://www.tng-project.org/data/docs/specifications/#sec5b) |
| Lineage | Descendant anchor, all snapshot-specific Subfind IDs, SubLink IDs, tree links, branch status, and source checksum. Full original trees support later merger labels. Keep all observations of a tree or lineage together in analysis splits. |
| Source image and render | Source link/hash, camera angles, source band IDs, WCS, native FoV, source and target pixel scales, exposure/calibration ID, per-band PSF ID, sky tile and seed, RGB parameters, JPEG codec settings, coverage fractions and paths, file hashes, and status. |
| Pixel products | Original FITS, linear flux in science and mock products, coverage and mask layers, and display JPEG. Retain a calibrated JPEG plus its manifest and enough original or intermediate data to regenerate it. |

## Rendering sequence

1. **Read and calibrate.** Validate the source FITS object, epoch, camera, band names and WCS. Convert surface brightness to flux in nanomaggies per pixel using the input angular pixel area. Preserve units and native arrays. Use all validated native pixels needed for the output, rather than training the survey render on the 40 kpc control aperture.
2. **Project and blur.** Center using verified WCS, put the image on the survey grid with a flux-conserving reprojection, and apply a unit-normalized coadd PSF separately to g, r and z. Include margins so flux can scatter into the target stamp. With empirical pixel-sampled PSFs, validate point-source widths and enclosed flux on the final grid to check that pixel integration is represented correctly.
3. **Add calibrated background in flux space.** Start with jointly located g/r/z blank-sky residuals from multiple DR8 South bricks, selected by masks and inverse variance. Verify the joint sky residual distributions, RMS and autocorrelation versus held-out patches. Record PSF, depth and noise provenance per stamp. Keep source Poisson noise an explicit extension that needs gain and exposure calibration. For matched time controls, offer a paired mode using the same observing profile and noise draws across comparisons.
4. **Record footprint.** A 512-pixel square spans roughly 134 arcsec. Some synthetic FITS cover only a fraction of that area. Emit a source-coverage mask and central coverage metrics. Outside the source, any rendered sky contains observational background only. Separate coverage decisions from missingness and sample selection. Keep fixed-physical rendering available for studies that need covered, comparable apertures.
5. **Encode.** Match the Legacy transform, flip FITS row orientation to match the viewer, and save deterministic RGB JPEGs alongside signed flux and masks. Lock renderer version, RGB stretch and JPEG settings. Use the verified real cutout pair to regression-test orientation and encoding.

## Rollout and acceptance

1. **Close the package gap on cached data.** Follow the first-build sequence above, including full-size calibration before the 512-pixel pilot export. Capture reproducible checksums, storage size, field coverage and failure statuses.
2. **Broaden the survey calibration.** After the cached pilot succeeds, extend the DR8 South calibration to several bricks spanning target seeing and depth. Keep the initial calibration as a reproducible profile and record which survey regimes each added calibration covers.
3. **Test extension at a bounded size.** Select another 20–50 descendants, preview their branches and coverage, and approve the byte budget before transferring. Confirm object joins, forecast accuracy, reliability under interruption, treatment of missing FITS, and JPEG/metadata synchronization. Keep the base population and failure reasons available for completeness checks.
4. **Scale with verified capacity.** The pilot mean is about 28 MB per native FITS. At full availability, 1,000 galaxies with four image epochs need about 112 GB of raw FITS. Twenty epochs need about 559 GB raw, or about 0.99 TB with the current derivative/tree retention profile. The 512-pixel JPEG render needs its own size measurement on the cached sample. The current workspace has about 23 GiB free. Confirm the retention policy, persistent volume and budget before launching the main run. [Measured pilot storage](../reports/dataset_summary.md#resource-estimate-for-the-main-collection)
