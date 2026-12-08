# AstroPT pilot trajectories

## Result

The 20 TNG50-1 histories moved through the frozen AstroPT embedding space, and many paths looked orderly. The order and displacement were about as strong when the snapshot-91 galaxy was held fixed and reobserved at the earlier redshifts. Under this render and checkpoint, the pilot does not establish an evolutionary manifold. Standardizing image geometry improved galaxy matching, which shows that the observation setup matters substantially to the result.

[All 20 paths](../data/phase2/trajectory_pca.png) · [Input and frozen-galaxy comparison](../data/phase2/input_comparison.png) · [Numerical results](../data/phase2/trajectory_metrics.json)

## Images and calibration

The run used 75 verified images from 20 histories at snapshots 72, 78, 84 and 91. Eighteen histories have each image. The other two contribute their available points. All 55 steps are between adjacent available epochs, and the missing snapshots remain absent. Each epoch starts with the idealized view-v3 HSC g/r/z images on a 40 kpc physical aperture. Flux is resampled to 0.262 arcsec/pixel at the source redshift. The aperture covers 4.6–39.6% of the 128×128 angular frame, with a median of 12.5%. Beyond the aperture only the simulated background is present. The RGB transform uses the Legacy viewer’s band scales with the HSC bands, and JPEG quality 90 is an approximation. HSC and Legacy bandpasses differ. [Legacy Survey RGB convention](https://www.legacysurvey.org/faq/) · [IllustrisTNG image specification](https://www.tng-project.org/data/docs/specifications/#sec5_5)

I estimated an empirical coadd PSF in each band by aligning, background-subtracting, and median-stacking isolated Tractor point sources in public Legacy Survey DR8 south brick `1501p020`. Kernels are normalized to unit flux and truncated at 13 coadd pixels. The seeing-map check uses each public PSF FWHM map’s field median to set a separate Gaussian kernel. The empirical widths come from the stacked kernels’ azimuthally averaged half-maximum profiles. The `psfsize` product reports an exposure-weighted seeing quantity. [DR8 file descriptions](https://www.legacysurvey.org/dr8/files/) · [Public DR8 brick](https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr8/south/coadd/150/1501p020/)

| Band | Stars stacked | Empirical FWHM | Seeing-map median | Robust sky RMS |
| --- | ---: | ---: | ---: | ---: |
| g | 9 | 1.185″ | 1.327″ | 0.0028 nMgy/pixel |
| r | 10 | 0.977″ | 1.098″ | 0.0052 nMgy/pixel |
| z | 27 | 0.811″ | 1.032″ | 0.0136 nMgy/pixel |

The noise bank contains 541 distinct, co-spatial, nonoverlapping 128×128 sky tiles from the same brick. Each tile comes from coadd minus Tractor model in clean masked regions, normalized using the local inverse variance and rescaled to the band's median depth. This retains empirical spatial and inter-band noise statistics, including a horizontal neighboring-pixel correlation of about 0.13 in each band. Each epoch uses eight reproducibly sampled sky tiles, paired across observing setups so the actual and control frames use identical noise for that comparison. Tiles can recur across different epochs. This models one coadd field and depth. It omits explicit galaxy shot noise, blending and the survey-wide distribution of PSFs and depths.

## Model and controls

The published nominal AstroPT-1M checkpoint (`030000_ckpt.pt`, 1,198,592 total parameters) was loaded strictly into the original v1 code and frozen for CPU inference. The 128×128 center crop matches the central 64 patches of the 512×512 input under the published spiral indexing. Each 16×16 RGB patch is standardized using the upstream unbiased standard deviation and epsilon. The model's last transformer block is pooled over the 64 tokens before the final normalization, as in the upstream embedding method. The recorded vectors have 128 components. I checked the spiral against the original implementation and checked the pooled values against the published `generate_embeddings` method. [AstroPT paper](https://arxiv.org/html/2405.14930) · [Checkpoint](https://huggingface.co/Smith42/astroPT/blob/33a28a624b8d06ac8ec24e052179defd73d0a46b/models/fully_trained/0001M_params/030000_ckpt.pt) · [Pinned v1 code](https://github.com/Smith42/astroPT/tree/9b4daa78b27c6c5ded86028837f958eeae1da6c3)

- The evolving observations use the matched image at each simulation snapshot. The fixed-galaxy control uses the same galaxy’s snapshot-91 image at every epoch, reobserved at the epoch's redshift with angular-diameter scaling and an approximate `(1+z)^−4` dimming law. Matching these controls at snapshot 91 gave identical vectors.
- The common-geometry control renders each actual snapshot at the snapshot-91 angular footprint and applies the same simple dimming conversion. The epoch images retain their varying rest-frame wavelength content. This control does not synthesize exact K-corrections.
- The random-weight comparison passes the same observations through one randomly initialized instance of the architecture. Both this comparison and the published checkpoint used forward inference only.

## Full-space trajectory checks

Distances and ranks use the full 128-dimensional vectors. The PCA is a visualization, with common axis limits across galaxies and independently scaled horizontal and vertical axes. The first two axes explain 61.2% and 8.9% of the variance of the evolving, noise-averaged embeddings. Each solid path shows the eight-sky mean at each observed epoch. Dashed paths show the fixed-galaxy controls.

| Condition | Median step length | Same galaxy nearest at next epoch | Chronological path shortest, allowing reversal |
| --- | ---: | ---: | ---: |
| Empirical PSF + sky, evolving | 0.0787 | 12/55 | 12/18 |
| Empirical PSF + sky, fixed galaxy | 0.0769 | 13/55 | 13/18 |
| Seeing-map Gaussian + sky, evolving | 0.0767 | 13/55 | 15/18 |
| Seeing-map Gaussian + sky, fixed galaxy | 0.0770 | 13/55 | 15/18 |
| Empirical PSF + sky, common geometry | 0.0719 | 38/55 | 10/18 |
| Empirical PSF + sky, random weights | 0.0493 | 11/55 | 5/18 |

The reference for nearest-neighbor matching is all other available descendants at the same target snapshot. Uniform rank would give about 2.9 correct matches in 55 steps under this candidate set. Path order compares each four-point chronological path against all 24 orders of the same points. A path and its reversal have the same length. The evolving chronological paths had a median length of 0.831 times their own mean shuffled length, compared with 0.824 for the fixed-galaxy control. Thus both conditions look temporally ordered.

On single noise draws, the median evolving step was 0.185 and the fixed-galaxy step was 0.183. Changing only the sky tile for the same image gave median displacement 0.171. The same-noise distance between the evolving and fixed-galaxy inputs at early epochs was 0.036. Images at each epoch are paired across conditions, but the draw is independent between epochs. Widening the PSF using the map values gives the same qualitative comparison.

Matching on individual sky draws ranged from 3/55 to 10/55. Excluding the largest SubLink tree group leaves seven complete histories and three shortest chronological paths. The sample is small, several galaxies share tree membership, and the same histories contribute repeated epochs. These are descriptive comparisons without a population-level claim. The strong gain under common geometry is evidence of improved galaxy matching under this transform, and the fixed-galaxy result shows why ordering by itself does not identify intrinsic evolution. A common redshift and common rest-frame photometry across more independent histories would better isolate morphology from apparent size, dimming, passband shifts and noise.

## Do the four snapshots form four clusters?

K-means was fitted in all 128 embedding dimensions with Euclidean distance and 50 initializations. The fit never sees the snapshot labels. I compared silhouette scores over k = 2–8, then forced k = 4 and compared the assignments to the four sampled epochs with adjusted Rand index (ARI). An ARI of 1 is exact agreement and random agreement is near 0. I also calculated silhouette directly using the snapshot labels. Negative values indicate high overlap. Each row is one of 75 observed galaxy epochs. The eight sky realizations are averaged per row.

| Condition | Best k tested | Silhouette at best k | Silhouette at k = 4 | ARI at k = 4 | Snapshot-label silhouette |
| --- | ---: | ---: | ---: | ---: | ---: |
| Evolving, empirical PSF + sky | 2 | 0.571 | 0.199 | 0.070 | −0.058 |
| Fixed galaxies reobserved | 2 | 0.556 | 0.232 | 0.073 | −0.064 |
| Evolving, common geometry | 2 | 0.568 | 0.219 | −0.021 | −0.053 |

The four-cluster fit assigned all 36 images from snapshots 72 and 78 to just two of its four clusters. The other clusters mainly contained late-epoch images. The slightly positive ARI reflects a weak epoch association, and the fixed-galaxy reobservation reproduces it. An alternate seeing-map PSF gives essentially the same ARI for both evolving and fixed galaxies (0.070 in each). The eight individual sky draws give evolving ARIs between 0.017 and 0.090. The permutation reference shuffles snapshot labels inside each galaxy history and preserves its observed epochs. Its tail fractions are descriptive, given shared tree membership and observing conditions.

A separate labeled nearest-centroid probe reached 49.1% balanced snapshot accuracy when holding out entire SubLink trees, compared with 25% chance for four equally weighted epochs. The fixed-galaxy control reached 41.2%, and the common-geometry arm reached 42.5%. Partial predictability is compatible with a gradient or overlapping distributions. The probe does not test for discrete clusters and the difference between conditions is not a population-level result. The silhouette comparison identifies the preferred partition among the tested k-means fits. It does not establish that the distribution contains two physical populations. Four simulation outputs sample a continuous history and do not require four disjoint clouds.

[Snapshot-colored projections and cluster count matrices](../data/phase2/snapshot_clustering.png) · [Metrics and checks](../data/phase2/snapshot_clustering.json) · [Per-epoch cluster assignments](../data/phase2/snapshot_clusters.parquet)

## Capacity check with AstroPT-89M

The AstroPT paper reports that validation loss begins to saturate around 89M and uses that checkpoint for its embedding analysis alongside 1M. I ran the fully trained v1 30,000-step 89M checkpoint on CPU with frozen parameters. It contains 89,873,664 parameters and twelve transformer blocks, with 768-dimensional pooled embeddings. The publisher's SHA-256 and the upstream embedding calculation were verified. The two runs use identical epochs, image processing, sky-tile IDs, and evaluation settings. Sample render tensors and epoch tables matched exactly. The 89M run repeats both PSF variants but omits a new random-weight run. [AstroPT paper](https://arxiv.org/html/2405.14930#S3) · [Published 89M checkpoint](https://huggingface.co/Smith42/astroPT/blob/33a28a624b8d06ac8ec24e052179defd73d0a46b/models/fully_trained/0089M_params/030000_ckpt.pt)

| Check | 1M evolving | 89M evolving | 89M fixed galaxy, reobserved |
| --- | ---: | ---: | ---: |
| Preferred k by silhouette among 2–8 | 2 | 2 | 2 |
| Snapshot agreement at forced k = 4 (ARI) | 0.070 | 0.110 | 0.087 |
| Snapshot prediction, tree held out | 49.1% | 46.4% | 45.1% |
| Same galaxy nearest at next epoch | 12/55 | 15/55 | 10/55 |
| Chronological path shortest, allowing reversal | 12/18 | 14/18 | 16/18 |

At 89M, the preferred two-way evolving partition had 70 and 5 members. The silhouette scores were 0.533 at k = 2 and 0.177 at k = 4. Snapshot labels still have negative silhouette (−0.050). Under the alternative wider seeing-map PSF, ARI was 0.093 for evolving galaxies and 0.084 for fixed reobservations. Within 89M, one-draw median displacement was 6.16 for evolving time steps, 6.14 for fixed reobservations, and 5.75 for repeated sky realizations of one image. Absolute embedding distances are specific to each checkpoint.

With common geometry, 89M recovers the same galaxy at 43/55 next-epoch steps, compared with 38/55 for 1M. Its k = 4 snapshot ARI in that setting is −0.011. The larger model shows some improvement in retaining galaxy identity under matched geometry. Four separable epoch populations still do not emerge, and apparent time ordering remains comparable to fixed galaxies reobserved at the original redshifts. This comparison is limited to the 20 histories, a single viewing direction and observation calibration, and the original v1 checkpoint family.

[Side-by-side checkpoint comparison](../data/phase2/astropt-89m/checkpoint_comparison.png) · [89M snapshot clustering](../data/phase2/astropt-89m/snapshot_clustering.png) · [89M trajectory plots](../data/phase2/astropt-89m/trajectory_pca.png) · [Comparison data](../data/phase2/astropt-89m/checkpoint_comparison.json)

## Is the motion shared across galaxies?

Galaxy `TNG50-1:91:13` has four observed embedding points. Its eight-sky means trace a visible path in the pilot PCA, and the snapshot-91 galaxy reobserved at earlier redshifts traces a broadly similar path. Individual sky realizations scatter around the plotted mean. The endpoints coincide by design. The connecting lines show time order and do not interpolate missing states.

I tested directions in the full 768-dimensional 89M embeddings. For each of the 55 consecutive available epoch pairs, I calculated the displacement for the evolving galaxy and for its fixed-galaxy control. The residual is the evolving displacement minus the control displacement. I split the eight matched noise draws per epoch into groups of four and computed cosine agreement across the two groups. Positive cosine denotes alignment. The reported values are medians across steps and then across all 35 unordered splits of the sky draws; the range is a sensitivity check over splits, not a confidence interval.

| Direction comparison | Median cosine | Range across sky splits |
| --- | ---: | ---: |
| Same evolving galaxy and epoch step | 0.225 | 0.178–0.276 |
| Same fixed galaxy and reobservation step | 0.186 | 0.131–0.227 |
| Same galaxy's residual step | 0.558 | 0.495–0.593 |
| Residual steps of galaxies in different trees, over the same snapshot interval | 0.057 | 0.038–0.070 |

The across-tree comparison uses 301 eligible step pairs. These comparisons share galaxies and are descriptive. The original evolving and fixed steps have median cosine 0.965 when derived from identical sky draws, which can inflate directional agreement. Using disjoint sky halves gives 0.204 for the original four-versus-four split, comparable to the 0.229 within-evolving split-half repeatability there. The matched subtraction reduces shared sky effects. Its reproducible residual is consistent with differences in each galaxy's rendered image over time, including differences from the approximate observation operator. Weak alignment across trees shows no clear common direction across galaxies under this test. A curved or branched manifold could have different local tangent directions.

To isolate physical evolution, a larger test would render each epoch through the same rest-frame bandpasses, projection, physical resolution, PSF and noise distribution. It would hold galaxy state fixed and vary each observational factor as a separate control. Displacements should repeat across skies, exceed static and time-order controls, and predict independent physical changes such as stellar-mass growth or declining sSFR on held-out merger trees. Evidence for a shared manifold would require showing that held-out tracks lie near the same lower-dimensional geometry with denser sampling, using the full embeddings. Neither paths connected in PCA nor four snapshot labels establish that geometry.

[One galaxy and its matched control](../data/phase2/astropt-89m/example_trajectory_controls.png) · [All pilot trajectories](../data/phase2/astropt-89m/trajectory_pca.png) · [Direction checks](../data/phase2/astropt-89m/trajectory_directions.json)

## Do the whole histories share a time direction?

Using all 75 existing embeddings at snapshots 72, 78, 84, and 91, I fitted a linear slope against cosmic time in all 768 dimensions for each family in each sky realization. Nineteen histories have a measurable slope. Subfind 686931 has only one image. The reference for each family is an average direction from the other merger trees, weighting each source tree equally. I measured cosine alignment using disjoint sky halves and took the median for each family over all 35 splits. One denotes parallel directions and zero denotes perpendicular directions. The ranges in the figure reflect sky splits.

| Condition | Positive family alignments | Median alignment |
| --- | ---: | ---: |
| Evolving images at their source redshifts | 19/19 | 0.520 |
| Fixed galaxy reobserved at each redshift | 19/19 | 0.521 |
| Evolving images rendered at common geometry | 18/19 | 0.315 |
| Evolving slope minus fixed-control slope | 19/19 | 0.295 |

The tree-balanced consensus vectors for evolving and fixed observations have cosine 0.894 using different sky halves. The residual trend weakens when snapshot 91, where the fixed and evolving inputs coincide by design, is excluded. Positive residual alignment falls to 13/18, with median 0.109. This test detects a common long-baseline component and is compatible with weaker agreement for individual same-interval steps. Its fixed-galaxy control reproduces the dominant direction without evolution. The residual is sensitive to the endpoint and to the approximate redshift transform, so its physical attribution remains unresolved. Eight merger trees contribute measurable slopes. The per-family sign count is descriptive and does not represent 19 independent trials.

[Show all 20 families](../data/phase2/astropt-89m/common_time_direction.png) · [Per-family data and endpoint sensitivity](../data/phase2/astropt-89m/common_time_direction.json)

## Reproduce

From the repository root with the pilot data available and the project virtual environment active, install CPU PyTorch 2.8 and einops 0.8.1. The downloads are public. The run settings and brick calibration JSON record SHA-256s and the inference settings.

```sh
python -m pip install 'torch==2.8.0' --index-url https://download.pytorch.org/whl/cpu
python -m pip install 'einops==0.8.1'
scripts/phase2/fetch_sources.sh
python scripts/phase2/calibrate_dr8.py data/phase2/sources/dr8-1501p020 data/phase2
python scripts/phase2/run_astropt.py
python scripts/phase2/analyze_trajectories.py
python scripts/phase2/check_snapshot_clusters.py
```

[Epoch index](../data/phase2/epochs.parquet) · [Embeddings](../data/phase2/embeddings.npz) · [PCA coordinates](../data/phase2/pca_points.parquet) · [Run settings](../data/phase2/run_settings.json) · [Calibration and input hashes](../data/phase2/dr8_calibration.json)

After the 1M run, reproduce the model-capacity check with the same pilot and DR8 calibration.

```sh
scripts/phase2/fetch_sources.sh data/phase2/sources 89m
python scripts/phase2/run_astropt.py --model 89m --threads 4
python scripts/phase2/analyze_trajectories.py --work data/phase2/astropt-89m
python scripts/phase2/check_snapshot_clusters.py --work data/phase2/astropt-89m
python scripts/phase2/compare_checkpoints.py
python scripts/phase2/check_trajectory_directions.py
python scripts/phase2/check_common_time_direction.py
```
