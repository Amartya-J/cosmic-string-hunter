# Can we test variable image separations on fresh Hubble sky?

**23 December 2026 · Feasibility study.** Start with a 120 arcsec track on development tile 066. Compare the current outer-thirds rule against a rule allowing two distinct lensed galaxies anywhere along the track, separated along it by at least 40 arcsec. Keep a baseline that sums pair weights. A successful test must also measure accidental matches in the larger search area.

## What changes when we stop placing a galaxy at each end?

The [previous image experiment](linked_search.md) recovered 59 of 65 bright, deliberately populated tracks. On the same 65 rectangles we now sampled 4,096 lines each, with normals within 12 degrees of horizontal and offsets within 1.35 arcsec. Using actual catalog positions, only 604 of 266,240 placements (LePhare) or 550 (EAZY) had eligible centers at both ends, spread across 27 or 26 rectangles. Even a uniform 0.8 arcsec split yielded 18,268 such placements. The original result measures recovery **given** artificial targets at both ends.

The next comparison holds the sky, angles and offsets fixed across lengths. It uses the [earlier mask-qualified cohort](../results/length066.json) of 8,592 placements on 251 development windows. Each cell counts placements with suitable galaxy centers. Two galaxies would produce two doubles in the ideal point-source model.

| Required support | LePhare | EAZY |
|---|---:|---:|
| 46.08 arcsec, one galaxy in each outer third | 17 | 18 |
| 120 arcsec, one galaxy in each outer third | 109 | 102 |
| 120 arcsec, any two at least 40 arcsec apart | **196** | **199** |
| 120 arcsec, any two at least 15.36 arcsec apart | 338 | 335 |
| 120 arcsec, any two regardless of distance | 434 | 428 |

The 40 arcsec requirement retains the minimum spread implied by the long track's outer thirds while permitting one galaxy in the middle third. It adds 87 and 97 opportunities respectively. A 15.36 arcsec span is a sensitivity check. Shorter spans may admit fragments of a single extended object. We chose the 40 arcsec comparison on development data. Its effect on recovery and alarms remains unknown.

**Calculation.** For an illustrative straight string perpendicular to the line of sight at redshift 0.5 with dimensionless tension 10⁻⁷, the separation is 0.5184 arcsec times the lens-to-source over observer-to-source angular diameter distance ratio. A center must lie within half its predicted separation of the line. The nominal pair range is 0.2–5 arcsec. The triplet study additionally checks 12 pixels of clearance for both predicted images. The matched study uses the earlier three-trace mask test along the whole 120 arcsec corridor. Its panels are defined along the tangent, unlike the fixed rows in the triplets. The two cohorts have different sampling distributions.

Of 2,863 selected centers, 1,821 have usable isolated redshift matches. Missing or foreground values contribute no doubles here. Missing associations may hide crowded systems. The two estimates use many of the same galaxies. Repeated placements share sky and provide no independent sample size. Catalog eligibility alone cannot establish peak resolution, physical completeness, or discovery. [Model assumptions and sources](regions_and_population.md) · [Counts by window](../results/opportunity066.csv) · [Totals](../results/opportunity066.json)

## Ten development cases before the full experiment

The [pilot list](../results/pilot_lines066.csv) fixes two lines apiece with zero, one, compact multiple, widely separated interior, or opposite-end eligible centers under LePhare. Rows use zero-based 066 pixel centers, normal angle in radians, signed perpendicular offset in arcseconds and all intersected positive-width IDs before the separation cut. All ten window IDs are distinct and no intersected source ID repeats. Backgrounds can overlap. These are engineering cases, deliberately enriched and excluded from any rate estimate.

1. Build noiseless models for the galaxies around each track on 066. Preserve positions, flux, shape and nearby blends. Fit through the local point spread function. Render the same underlying scene with and without lensing, replacing modeled light once in a common residual background. Check residuals for surviving original cores. Reject a failed subtraction explicitly. Never copy noisy stamps to both sides.
2. On each side of the line, sample the source plane displaced toward the line by half that galaxy's splitting. Keep foreground light unchanged. Include one-sided and partially duplicated light even when a center misses the strip. Convolve each model once with the local response, then add consistent photon noise. Test flux, image spacing, astrometry, masks and the zero-tension identity. Compare unlensed reconstructions with untouched cutouts for changes to peak counts and alarms.
3. Time ten injections and record memory, dense-field failures and coverage. Use tiled processing if needed, with overlapping borders and unique source IDs. Stop on an input mismatch, registration error of at least one pixel, failed reconstruction checks or less than 2 GB free. Keep tuning confined to development data.
4. Freeze the renderer, search grid, full-scan statistic, recovery tolerances and exclusions before using new sky. Repeat with redshift draws from the [COSMOS2020 distributions, section 4.7](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/COSMOS2020_DR4_1_1.pdf) and explicit missing-redshift scenarios. Report any unavailable distributions. The point estimates used here cannot measure this uncertainty.

## Fresh sky and the limits of the pilot

[Proposed split](../configs/validation_design.json) · [Header checks and hashes](../results/validation_headers.json) · [NASA/IPAC IRSA archive](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/)

| Role | COSMOS ACS tiles | Permitted use |
|---|---|---|
| Previous data | 066, 069, 089, 099 | Develop on 066 and retain previous audits |
| Calibration | 026, 032, 074 | Set thresholds from unmodified sky, including every trial in the scan |
| Validation | 028, 030, 050, 052, 104, 114 | One frozen evaluation after calibration |

Tile 102 was excluded because its conservative bounding circle overlapped that of 089. The nine remaining candidates passed all 72 comparisons against previous sky and one another, with a minimum gap of 317.905 arcsec between 441 arcsec circles. Science and weight headers agreed to within 0.01 pixel on a 5 by 5 grid. Only compressed file prefixes were retrieved. Exposure coverage, registration against catalogs, depth and image quality still need checks. No new tile was scored. Shared survey processing can produce correlated errors across disjoint fields.

**Area budget.** The earlier 512 by 1,536 pixel grid fits at most 481 triplets per tile before masking, or 2,886 on six validation tiles. A more conservative all-angle 120 arcsec test needs 4,000 pixels along a track. Using 4,032 pixel squares, a 32 pixel gap and 64 pixel margins gives five per axis, or just 150 test squares. At this size even zero discordances give a one-sided component bound of 1 − 0.0125^(1/150) = 2.88% in the existing paired procedure. The ±2 percentage point criterion cannot pass. The [previous planning simulation](../results/alarm_design.json) reached about 85% joint success at 3,000 independent windows for 5% discordance and fixed thresholds. At 25 squares per full tile that scenario would require 120 tile equivalents before masks. The current archive inventory has only 81 entries, some overlapping or partially covered.

**Decision.** Measure feasibility and uncertainty first. To test equal alarm rates, expand to independently calibrated survey fields or design a separate, prospectively powered narrow-strip experiment with a restricted angle range. Overlapping rotations cannot supply extra independent sky. Estimate the effect of clustering and calibration uncertainty from development and calibration data before opening validation scores.

## What counts as success

- Draw random lines before consulting galaxy positions. Retain empty, single and multiple crossings. Report correctly localized recoveries per random line separately from recovery conditional on two eligible doubles. Record mask failures, partial images and failed renders. The enriched pilot never enters either denominator.
- Run all methods on identical inputs. Require two disjoint true source matches on the winning line, angle error at most 6 degrees and perpendicular error at most 0.6 arcsec at both true support positions. Report chance matches on displaced truth and rotated, streak, merger and halo controls. Evaluate continuation without demanding a source in an empty extension.
- Use untouched fields for the primary alarm comparison. Lock thresholds at the nominal 5% tail on calibration sky, then publish paired disagreements, individual tile counts and uncertainty with spatial grouping. With only six validation tiles, report leave-one-tile-out variation and label intervals exploratory. A claim of superiority requires the original [alarm criteria](transfer089.md) and a positive paired recovery difference with uncertainty excluding zero. If results inform a change, reserve different sky for its test.

## Reproduce

Run the first command with the original 066 mask and tracked catalog products. The second uses HTTP byte ranges and caches the first 32 KiB of each file. The tests replay the triplets and independently verify the ten pilot lines from the tracked catalog without downloading images.

```sh
python -m src.opportunity066
python -m src.validation_headers
python -m pytest -q tests/test_validation_design.py
```

## Finite-source and subtraction tests on 066 · 29 December 2026

The [manuscript appendix](../paper/figures/finite_source_appendix.pdf) shows how one catalog galaxy contributes light to a track previously labeled empty. We replayed all ten pilot lines against the selected catalog. A galaxy was considered only if its center projected within the 120 arcsec segment, it had a positive split under the chosen redshift estimate, and its center fell within five intrinsic Gaussian standard deviations of the strip edge or inside the strip. Light spilling across the two ends from galaxies centered beyond them is outside this calculation. The two redshift estimates use overlapping measurements.

Each unit-flux circular Gaussian uses the ACS half-light radius in native pixels. We divided by √(2 ln 2) and subtracted the variance of an assumed 1.25-pixel Gaussian point spread function. The variance remained positive for every selected source. These sizes and the PSF are approximations. The maps use the actual catalog pixel phase and track angle, eight subpixels per axis, a signed shift toward the source plane on each side of the string, and one normalized image-plane convolution. [ACS catalog definitions](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html)

For signed center offset u, split d, intrinsic Gaussian width s, and standard normal cumulative distribution Φ, the extra flux in units of the unlensed flux is Φ((d/2−u)/s) − Φ((−d/2−u)/s). The expression counts the source-plane light seen on both sides. The largest absolute discrepancy between this integral and the summed pixel model was 0.000171 times the unlensed flux across 108 model stamps. The stamps contain neither neighboring sources nor sky or photon noise.

| Development measurement | LePhare | EAZY |
|---|---:|---:|
| Source–track stamps rendered | 57 | 51 |
| Centers inside the positive-width strip, including subthreshold splits | 18 | 15 |
| Off-center sources with at least 10% extra flux | 8 | 8 |
| Tracks containing those sources | 5 | 5 |
| Those eight sources with split ≥0.2 arcsec | 5 | 5 |

The same eight source IDs cross the descriptive 10% threshold under both estimates. Field 118 contains zero positive-width centers inside its strip. Catalog source 6209 has a LePhare split of 0.164 arcsec and a center 0.029 arcsec beyond the strip edge. Its predicted extra flux is 27.4% (26.6% for EAZY). The split is below the detector's minimum pair separation. The models measure integrated light only. [All stamp measurements](../results/finite_source066.csv)

**Observed-image check.** An independent diagnostic used all three selected galaxies in the archived 512-pixel cutout of development field 281, the crowded example from Figure 2. This cutout is separate from the ten selected tracks. We fitted a sky plane and positive-amplitude check with either a fixed circular profile or an image-plane ellipse with free widths, orientation and centroid (within three pixels of the catalog center). Fitting used alternating 4 × 4 pixel blocks inside four catalog-derived standard deviations. The statistic is the maximum absolute residual block mean inside two standard deviations, centered by the median and divided by the robust scatter of held-out reference blocks between three and 4.5 standard deviations. Blocks had to fit wholly inside each evaluation zone. A positive fitted amplitude and a statistic at most five constituted the engineering check. Spatial correlations, field selection and the small sample preclude a probability interpretation.

| ACS ID | Fixed circle | Fitted ellipse | Ellipse check |
|---|---:|---:|---|
| 11839 | 10.4 | 4.1 | Pass |
| 12036 | 2.2 | 2.0 | Pass |
| 12353 | 305.2 | 81.1 | Fail |

Passing this residual check does not establish that the galaxy's shape, wings or noise are faithfully reconstructed. The ellipse fits are in observed-image space. For 12353, a strong residual survives. Carry this case forward for a joint galaxy-and-neighbor fit through a stellar PSF, retain its failure record, and check performance on different development stamps. Full-track injection also requires the raw science and mask, local stellar kernels, paired noise and reconstruction checks on each field before scoring. [Subtraction measurements](../results/subtraction066.csv)

Reproduce the numerical checks and regenerate the appendix with the tracked inputs and normal research environment.

```sh
python -m src.finite_source066
python -m src.subtraction066
python -m unittest discover -s tests -p test_finite_source066.py
python paper/finite_source_appendix.py
python paper/build.py
```

## Four-component galaxy-light model

A compact nucleus and broader emission left circular bands of residual light in the single-ellipse fit to galaxy 12353. We fitted four positive elliptical Gaussian components and a sky plane to the original training pixels. Each component has its own shape, angle and center (within three pixels of the catalog position). Their intrinsic axes broaden in quadrature under an assumed circular Gaussian point-spread function of width 1.25 native pixels. The fitted amplitudes refer to the blurred image. The saved model can return a sky-free intrinsic profile with the same integrated flux. The component sizes are numerical descriptions of the light distribution. Their physical decomposition and the telescope PSF are uncertain. [Multi-Gaussian expansion background](https://doi.org/10.1046/j.1365-8711.2002.05412.x)

The fitter minimizes pixel-space squared error with analytic derivatives and damped least squares. The original held-out checkerboard reproduces the previous ellipse score. A second fit exchanges the training and evaluation blocks. We retain every catalog galaxy in the archived cutout. Peak error is the largest absolute held-out central block mean after subtracting the reference median, divided by the reference scatter. Core RMS is measured on the same centered block means in native image units. The normalized score can move when the estimated background scatter changes. Both splits share the galaxy, image processing and correlated noise.

| Galaxy 12353 | Core blocks | Single-ellipse peak | Four-component peak | Single-ellipse RMS | Four-component RMS |
|---|---:|---:|---:|---:|---:|
| Original split | 115 | 81.13 | 20.60 | 0.09486 | 0.01273 |
| Swapped split | 117 | 145.30 | 24.12 | 0.10838 | 0.01292 |

Both comparisons also reduce the absolute peak in native image units (0.3653 to 0.0738 and 0.6292 to 0.0920). On galaxies 11839 and 12036 the four-component peak ranges from 1.85 to 2.69 across the two splits. Exploratory fits to 12353 added two or four freely oriented components seeded on smoothed positive *training* residuals. They further reduced RMS, but none brought the peak below five. The four-component model is the reported baseline. Galaxy 12353 still fails injection acceptance. Independent exposure data, empirical stellar kernels and noise measurements would help distinguish remaining source structure from photon and resampling noise.

[Illustrated comparison](../paper/figures/galaxy_light_appendix.pdf) · [All comparisons](../results/galaxy_light066.csv) · [Fitted parameters for all three galaxies and both splits](../results/galaxy_light_models066.json)

Run `python -m src.galaxy_light066` for the tables and model parameters. Run `python -m unittest discover -s tests -p test_galaxy_light066.py` for the derivative, flux and held-pixel leakage checks. Run `python paper/galaxy_light_appendix.py` and then `python paper/build.py` to regenerate the appendix and manuscript.
