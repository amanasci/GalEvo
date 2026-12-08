# Official data sources

Investigation date: 2026-12-02. Public documentation and the Bottrell paper were retrieved. The API root, both official inventory links, the cited TNG100 FITS URL, and a documented-format TNG100 MPB request returned HTTP 403 without credentials. The API root supplied the detail that no API key was sent. Documentation establishes intended coverage. Live authenticated responses are required to confirm inventory cardinality, payload layout, and file sizes.

## IllustrisTNG HSC-SSP supplementary catalogue

- The catalogue specifications request citation to Bottrell et al. and Eisert et al. (listed there as in preparation). The catalogue covers TNG50-1 and TNG100-1 for snapshots 72–91 (roughly (0.4 \ge z \ge 0.1)). The full snapshots 72, 78, 84 and 91 have approximate redshifts 0.4, 0.3, 0.2 and 0.1. Other redshifts come from authenticated snapshot metadata. The public release uses total bound stellar-mass thresholds (10^9 M_\odot) and (10^{10} M_\odot), respectively, and excludes `SubhaloFlag=0`. The paper reports 58,737 TNG50 and 124,686 TNG100 galaxy-snapshot selections in this range. These are publication counts, with a different denominator from snapshot-91 galaxies and from validated FITS. [Data specifications §5(5)](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al. 2024, 2023 preprint](https://arxiv.org/abs/2308.14793)
- SKIRT Monte Carlo dust radiative transfer produces idealized observer-frame images with HSC `grizy`, CLAUDS `u`, and CFHT MegaCam `r`. The paper describes additional UKIDSS and Spitzer bands for some TNG50 snapshots. Inspect the release FITS before claiming those bands exist in a downloaded product. Light can include FoF companions and intragroup or intracluster light. The native idealized scale is 100 physical pc/pixel and the nominal FoV ranges from 50 to 500 kpc. [Data specifications §5(5)](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al. §2.2](https://arxiv.org/abs/2308.14793)
- Realistic `grizy` files incorporate actual HSC-SSP PDR3 Wide fields and seeing, with reconstructed PSF, variance and masks. The web specification rounds the scale to 0.167 arcsec/pixel, while the publication gives 0.168. The pipeline requires the image header or a separately verified mapping for the actual scale. Read the original FITS for ancillary products. [Data specifications §5(5)](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al. §2.3](https://arxiv.org/abs/2308.14793)
- Four lines of sight `v0`–`v3` form a tetrahedron. The public specification identifies `v3` with the box z-axis, which supports using that axis across snapshots. Camera direction sign, roll, handedness, projection keywords, and vectors for the other views still need per-file evidence. Camera rotation of the galaxy relative to the box remains possible. [Data specifications §5(5)](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al. §2.2.1](https://arxiv.org/abs/2308.14793)

## Routes and authentication

| Purpose | Official route relative to `https://www.tng-project.org` |
| --- | --- |
| Published image inventories | `/api/TNG50-1/files/skirt_images_hsc/`, `/api/TNG100-1/files/skirt_images_hsc/` |
| Cited idealized example | `/api/TNG100-1/snapshots/91/subhalos/388890/skirt/skirt_images_hsc_idealized_v0.fits` |
| Cited realistic example | `/api/TNG50-1/snapshots/91/subhalos/503737/skirt/skirt_images_hsc_realistic_v3.fits` |
| Exact snapshot redshift | `/api/{sim}/snapshots/` (verified 100 `number` and `redshift` records for TNG50-1) or `/api/{sim}/snapshots/{snapshot}/` |
| SubLink main branch toward higher z | `/api/{sim}/snapshots/{snapshot}/subhalos/{id}/sublink/mpb.hdf5` |
| SubLink branches for future merger analysis | `/api/{sim}/snapshots/{snapshot}/subhalos/{id}/sublink/full.hdf5` |
| Physical catalogue record | `/api/{sim}/snapshots/{snapshot}/subhalos/{id}/info.json` |
| Physical parent FoF record | `/api/{sim}/snapshots/{snapshot}/halos/{id}/info.json` |
| One specific field across an entire group catalogue | `/api/{sim}/files/groupcat-{snapshot}/?Subhalo=SubhaloMassType` or `?Subhalo=SubhaloFlag` |

The official API requires user registration and credentials. Use an HTTPS `api-key` header. Keep the key in `TNG_API_KEY` in the process environment. The client sends the API key only as an HTTPS header to the API origin. Authenticated live tests verified signed redirects from the API to `https://data-eu.tng-project.org` under `/file/`, `/tree/`, and `/info/`. Requests to that origin omit the API key, and the client does not log or persist signed redirect URLs. No numeric rate or concurrency limit was located in the API documentation. This project defaults to two workers and starts requests at least one second apart per official origin, honors `Retry-After`, and records HTTP errors. [Data access](https://www.tng-project.org/data/) · [API reference and authentication](https://www.tng-project.org/data/docs/api/) · [Register](https://www.tng-project.org/users/register/)

On 2026-12-03, the authenticated TNG50-1 inventory root returned 160 explicit snapshot × product × view partition URLs. Each authenticated partition uses a JSON `files` list. The adapter reads all 20 snapshot partitions for each configured product and view and checks every member URL against its partition. Raw JSON and checksums are retained. An unlisted object is absent from that official partition. The data construction run does not request listings for other views unless configured.

## Trees and cosmology

Use ordinary SubLink. `FirstProgenitorID` selects the branch with the largest integrated mass history. It refers to `SubhaloID`, while `SubfindID` is the index in the snapshot catalogue. SubLink can bridge missing snapshots. The original MPB and full-tree payloads are retained with checksums. `TreeID` groups related trajectories for splits, and `(simulation, snapshot, SubfindID)` identifies a repeated observation. [Data specifications §4](https://www.tng-project.org/data/docs/specifications/#sec4) · [API merger-tree endpoints](https://www.tng-project.org/data/docs/api/)

The documented cosmology has (h=0.6774), (\Omega_m=0.3089), (\Omega_\Lambda=0.6911), (\Omega_b=0.0486), (\sigma_8=0.8159) and (n_s=0.9667). Compute age and lookback time with the simulation's flat matter-plus-Lambda expansion. Preserve exact authenticated redshifts and use (a=1/(1+z)). [Simulation background](https://www.tng-project.org/data/docs/background/)

## Expectations from public documentation

The source documentation describes a FITS file per galaxy, view and product with comprehensive headers. Public documentation does not enumerate HDU numbers, extension labels, cube order, `BUNIT`, zeropoints, WCS keywords, or PSF HDU layout. Raw downloads can be checked and mapped without assuming any of these. Sample HDU layouts and the release mapping must be retained before derived products are interpreted. The paper's idealized archive figures are approximately 7.5 TB and 41 TB. They apply to the paper's release products. [Data specifications §5(5)](https://www.tng-project.org/data/docs/specifications/#sec5_5) · [Bottrell et al. §2.2](https://arxiv.org/abs/2308.14793)

## Verified live TNG50-1 idealized v3 FITS, 2026-12-03

Eight FITS across snapshots 72, 78, 84, and 91 were retrieved and fully checked. Each contains seven two-dimensional floating-point image HDUs. The primary HDU is the u-band image. Explicit `EXTNAME` and `FILTER` cards distinguish HSC r from MegaCam r. All eight files have `BUNIT='AB mag/arcsec2'` and header cards `SIMTAG`, `SNAPNUM`, `SUBHALO`, `CAMERA`, `INCL`, `AZIM`, `ROLL`, `REDSHIFT`, `FOVSIZE`, `CRPIX1/2`, `CRVAL1/2`, `CDELT1/2`, `CTYPE1/2`, and per-band `WLPIVOT`. Identity cards agree with the matched tree nodes. `INCL`, `AZIM`, and `ROLL` are all zero in the eight files, consistent with the documented simulation box z-axis. Physical pixel scale is slightly different from 0.1 kpc in individual headers. Headers contain no instrumental zeropoints or PSF images for this idealized product. The tested FITS contain no distributed near-IR planes. The inspected files establish no live FITS mapping for TNG100-1 or the realistic product. [Verified FITS mapping](../configs/hsc-tng50-idealized.yaml)
