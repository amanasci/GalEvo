# GalEvo

GalEvo builds **time-ordered galaxy image datasets** from IllustrisTNG. Choose a sample or supply descendant IDs, follow each galaxy's SubLink main progenitor branch, and export **512×512 Legacy-style RGB JPEGs** at the snapshots you select. Every image is linked to its galaxy, redshift, stellar mass, star formation rate, and specific star formation rate. Missing images are recorded alongside the physical measurements that remain available.

The renderer uses the official idealized HSC g/r/z mocks, applies a measured PSF in each band and adds co-located sky residuals from Legacy Surveys DR8 South. HSC passbands approximate DECam. GalEvo also retains the original FITS, linear-flux arrays and coverage maps for scientific checks. Collection and rendering run on CPU. [Pilot results](reports/legacy_render_pilot.md)

## Set up

```sh
git clone https://github.com/amanasci/GalEvo.git
cd GalEvo
python -m venv .venv
. .venv/bin/activate
python -m pip install -e .
```

[Register or sign in](https://www.tng-project.org/users/register/) to obtain your IllustrisTNG API key. Inject it into the local process environment or use a configured runtime secret. In Bash, interactive entry keeps the value out of shell history and files.

```bash
read -rsp 'IllustrisTNG API key: ' TNG_API_KEY
printf '\n'
export TNG_API_KEY
export GALAXY_DATA_ROOT="$PWD/data"
df -h "$PWD"
```

Prefer a verified persistent, sufficiently large volume for `GALAXY_DATA_ROOT` when available. Keep an export or backup of the workspace and manifests before any Cloud stop or machine replacement. Choose the same root in subsequent sessions to reuse source objects. The acquisition lock expects a local POSIX filesystem with flock semantics.

## Make your first JPEG dataset

The smoke config selects two TNG50-1 galaxies at snapshot 91 and requests four image epochs from each branch. Check the catalogue's `availability.parquet` before starting the FITS transfer. Prepare a [local DR8 calibration bundle](#prepare-the-dr8-calibration) before running `render`.

```sh
galaxy-evolution catalogue --config configs/smoke.yaml
galaxy-evolution build --config configs/smoke.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution render --run smoke --previews
```

The render command prints the manifest path under `manifests/smoke/renders/` in your data root. The manifest points to each JPEG and includes the physical metadata and availability status. The Git repository contains code, configurations, tests and reports. The raw FITS, calibration bundle and generated products live in the local data root.

### Choose your galaxies and snapshots

Use `histories` and `seed` for deterministic sampling, or set `descendants` to specific snapshot-91 Subfind IDs. Set `image_snapshots` to an explicit list or to `all` for the full interval from snapshot 72 through 91. For example, this config excerpt selects two named branches and requests all 20 epochs.

```yaml
run: two_galaxies_all_snapshots
histories: 2
descendants: [648200, 650347]
image_snapshots: all
```

Copy the remaining settings from `configs/smoke.yaml`. To reproduce the exact 20-family extension, use [`configs/pilot_all_snapshots.yaml`](configs/pilot_all_snapshots.yaml). [Full-window inventory and storage measurements](reports/pilot_all_snapshots.md)

## Collect in stages

```sh
galaxy-evolution inventory --config configs/smoke.yaml
galaxy-evolution catalogue --config configs/smoke.yaml
galaxy-evolution build --config configs/smoke.yaml
```

1. Confirm that the cached inventory enumerates the expected source files and representative snapshots for each simulation, product and view. The parser fails on unrecognized inventories. Save the observed layout and verify completeness against the official page before using absence as a scientific measure.
2. The raw smoke build stores checked FITS and HDU layout JSON under `processed/layouts/`, with `mapping_required` until the release layout is verified. Check `manifests/smoke/images.parquet` for actual raw paths, then run `galaxy-evolution inspect-fits PATH_TO_FITS`. Compare multiple files, confirm band order, selectors, units, aperture geometry, redshifts and camera metadata, and write the release mapping. The repository includes the verified TNG50-1 idealized mapping. Other products need their own audit. The structure below illustrates the format. The labels and HDU selectors need to come from the observed release files.
3. Run the smoke build twice with the same mapping. Confirm second-run transfer bytes, hashes, scientific arrays, and split/candidate manifests. Inspect the QC plots. Then build the pilot with `configs/pilot.yaml` and the verified mapping. Check measured sizes and capacity before starting Stage B.

```yaml
idealized:
  bands:
    hsc_g:
      hdu: VERIFIED_HDU_NAME_OR_INDEX
      # plane: verified_zero_based_index_if_cube
      # label_key: VERIFIED_HEADER_CARD
      # label: VERIFIED_LITERAL_VALUE
    # Fill in hsc_r, hsc_i, hsc_z, hsc_y, clauds_u, megacam_r,
    # plus additional bands present in the release.
  # primary_headers maps dataset names to verified primary-HDU cards.
  # Supported fields include camera_direction (comma-separated vector),
  # camera_inclination, camera_azimuth, camera_roll, redshift,
  # physical_kpc_per_pixel, and arcsec_per_pixel.
  # identity_headers supports simulation, snapshot, subfind, view and product.
  # Optional psf_hdus lists inspected names or indices.
```

```sh
galaxy-evolution build --config configs/smoke.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution validate --run smoke
galaxy-evolution report --run smoke --previews
galaxy-evolution build --config configs/smoke.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution build --config configs/pilot.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution validate --run pilot
galaxy-evolution report --run pilot --previews
```

Identical invocations reuse verified downloads and reattempt transient, budget and authentication failures. HTTP 404/410 receipts are sticky unless `--retry-missing` is supplied. Downloads restart from byte zero if interrupted before atomic completion. For a scientific configuration change, use a new run name and the same root. Transfer limits, disk reserve, request interval and worker count may change on resume. This retains previous table settings and shares the raw cache. Add products/views or change temporal sampling in a new run config while keeping `selection_product`, `selection_view`, and `seed` fixed to preserve the sampling order. TNG100 is a separate run. Raw FITS and trees are retained.

For Stage C, obtain approval for the measured budget and capacity. Set the approved limits in `configs/tng50.yaml` or a new run config and use `galaxy-evolution build --config configs/tng50.yaml --fits-mapping configs/hsc-tng50-idealized.yaml --approve-main`. The per-invocation transfer ceiling also counts retries, and the disk reserve is checked as bytes are written. Split manifests are per run. Use one consolidated manifest to assign splits if comparing combined runs. [Schema](docs/dataset_schema.md) · [Sources](docs/data_sources.md) · [Preprocessing](docs/preprocessing.md) · [Limitations](docs/limitations.md) · [Research log](docs/research_log.md)

## Read a complete sequence offline

```python
import os

from galaxy_evolution.dataset import GalaxyDataset

dataset = GalaxyDataset(os.environ["GALAXY_DATA_ROOT"], run="pilot")
requested = [72, 78, 84, 91]
for trajectory_id in dataset.trajectory_ids(simulation="TNG50-1"):
    trajectory = dataset.get_trajectory(trajectory_id, view="v3")
    available = dict(zip(trajectory["snapshots"], trajectory["image_available_mask"]))
    if all(available.get(snap) for snap in requested):
        sequence = [dataset.get_image(trajectory_id, snapshot=snap, view="v3")
                    for snap in requested]
        history = dataset.get_physical_history(trajectory_id)
        break
else:
    print("This release has no complete validated sequence for the requested snapshots.")
```

`get_image` defaults to native science arrays and also supports `raw`, `rgb`, `coverage` and `controlled`. No downloads occur during loading. Check RGB coverage independently before selecting any Phase II image sequence.

## Render the Legacy-style JPEGs

The pilot calibration is under `data/legacy_calibration/pilot`. Rendering an existing run uses its local image and physical-history manifests. It does not open a TNG connection. The same commands work with a newly collected run once its idealized FITS have been validated and extracted with an audited mapping.

```sh
galaxy-evolution render --run pilot --previews
# Use the manifest path printed by render.
galaxy-evolution validate-render --manifest PATH_TO_RENDER_IMAGES_PARQUET
```

The render command prints the manifest path and coverage and storage statistics. The output directory contains `images.parquet`, `profile.json`, `summary.json`, and the JPEGs, floating-point flux arrays and coverage maps. `validate-render` adds `validation.json`. For another data root, copy the calibration directory or supply it with `--calibration`. Repeating a render verifies and reuses file checksums. `--noise-mode paired` uses the same sky tile across epochs of each lineage and view for a controlled comparison.

```python
from galaxy_evolution.dataset import GalaxyDataset

dataset = GalaxyDataset("data", run="pilot", render_manifest="PATH_TO_RENDER_IMAGES_PARQUET")
trajectory = dataset.get_trajectory("TNG50-1:91:9", view="v3")
jpeg_pixels = dataset.get_image("TNG50-1:91:9", 72, representation="legacy_rgb")
coverage = dataset.get_image("TNG50-1:91:9", 72, representation="legacy_coverage")
```

The render manifest keeps requested missing epochs and matched properties including stellar, gas and halo mass, SFR, sSFR, and central/satellite status. The complete physical records are in the source run's `history.parquet`. Rendered `g/r/z` arrays contain simulated light plus residual sky in nanomaggies per pixel. Native HSC arrays are retained in their original units. The 512×512 JPEGs use the DR8 RGB transfer, 0.262 arcsec/pixel, an empirical PSF for each band and a co-located DR8 residual sky tile. Check `coverage_mean`, `coverage_center_mean` and the support maps when comparing epochs. [Rendering design and limitations](docs/legacy_pipeline_plan.md) · [Decision log](docs/research_log.md)

### Prepare the DR8 calibration

Reuse a GalEvo calibration directory containing `calibration.npz` and `calibration.json`, or build it from DR8 South brick `1501p020`. Put that brick's `image`, `invvar`, `psfsize` and `model` FITS products for `g`, `r`, and `z`, its `maskbits` FITS, and `tractor-1501p020.fits` in the same source folder. With the setup above, the default paths are as follows. [Public DR8 coadds](https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8/south/coadd/150/1501p020/) · [Tractor catalogue](https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8/south/tractor/150/tractor-1501p020.fits)

```sh
python scripts/phase2/calibrate_dr8.py "$GALAXY_DATA_ROOT/phase2/sources/dr8-1501p020" "$GALAXY_DATA_ROOT/phase2"
galaxy-evolution calibrate-legacy
```

These calibration steps use survey data and run without AstroPT weights. The default render uses the bundle in `legacy_calibration/pilot/` under the data root. Supply `--calibration PATH` to use a bundle stored elsewhere.

### Extend the sample

Copy `configs/pilot.yaml` to a new file, give it a new `run` name and raise `histories` within the available data budget. Keep the same simulation, selection product, selection view and seed to retain the existing sample and add galaxies in deterministic rank order. Use `descendants: [ID_1, ID_2]` with eligible snapshot-91 Subfind IDs for a targeted run, and set `histories` to the number of IDs. Keep the same data root to share the verified downloads across runs.

```sh
galaxy-evolution catalogue --config configs/pilot-extension.yaml
galaxy-evolution build --config configs/pilot-extension.yaml --fits-mapping configs/hsc-tng50-idealized.yaml
galaxy-evolution validate --run pilot-extension
galaxy-evolution render --run pilot-extension --previews
```

Use the `catalogue` result's `availability.parquet` to count listed image epochs before starting `build`. The audited pilot FITS averaged 28 MB each. The approved transfer budget, disk reserve and resource gate are documented under [Collect in stages](#collect-in-stages). [Pilot render report](reports/legacy_render_pilot.md)
