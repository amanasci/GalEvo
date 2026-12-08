# Legacy-style rendering pilot

The renderer processed the existing TNG50-1 pilot, using the idealized v3 HSC g/r/z images for 20 distinct descendants and four requested epochs. The source run contains 20 verified main progenitor branches, 400 physical records and 75 verified FITS files. This run reused those products offline. [Source collection report](dataset_summary.md)

| Snapshot | Requested | Rendered | Unlisted |
| --- | ---: | ---: | ---: |
| 72 | 20 | 18 | 2 |
| 78 | 20 | 18 | 2 |
| 84 | 20 | 19 | 1 |
| 91 | 20 | 20 | 0 |
| Total | 80 | 75 | 5 |

All 20 descendants have usable JPEGs. Eighteen have images at all four requested epochs, one has two images, and one has a single image. Each of the 75 unique simulated galaxy-snapshot pairs has one image at v3 and three noisy flux planes, one per band. The five unlisted epochs retain their physical records in the joined manifest. No renders failed. [Render manifest](../data/manifests/pilot/renders/dr8-south-hsc-grz/ed2f61304943d27b/images.parquet) · [Snapshot-91 contact sheet](../data/manifests/pilot/renders/dr8-south-hsc-grz/ed2f61304943d27b/preview-s91.png)

The output contains 9.83 MB of JPEGs, 218.79 MB of float32 flux in compressed NPZ files and 2.74 MB of coverage maps, using decimal units. On the second offline run, all 75 products were reused and the manifest checksum was identical. The validator checked all 80 rows with zero errors. [Summary](../data/manifests/pilot/renders/dr8-south-hsc-grz/ed2f61304943d27b/summary.json) · [Validation](../data/manifests/pilot/renders/dr8-south-hsc-grz/ed2f61304943d27b/validation.json)

The median native footprint covers 3.34% of the full 512×512 field and 53.48% of the central 128×128 pixels. Pixels outside PSF support contain only the injected residual sky. The source HSC filter curves differ from DECam. The PSF and residual sky represent one DR8 South brick, and its 15 tiles recur across the 75 images. Recurring residual structure could affect embedding comparisons. The package is ready to produce prototype inputs for controlled tests. An evaluation of astrophysical evolution needs to account for native coverage and repeated sky patterns, and test generalization to independent calibration fields. [Preprocessing design](../docs/legacy_pipeline_plan.md) · [Calibration measurements](../data/legacy_calibration/pilot/calibration.json)
