# Paired component and transfer protocol

This addendum describes the scoring plan in [components.json](../configs/components.json). The pilot and its retrospective curves remain unchanged. The 089 strip was chosen for spatial separation and substantial coverage in the archive index. It supplies a geographic transfer check within the same survey.

## What stayed fixed

The [nine objectives](../src/components.py) share the local-maxima detector, common valid cutouts, grid, general-graph matching algorithm and tie rules from [the revised search](scoring.md). A detector output can belong to at most one selected pair. Geometry counts valid edges. The full similarity objective maximizes their summed weight. Only positive weights can contribute to a weighted solution. Dropping correlation removes the zero-weight gate on anticorrelated pairs as well as changing their weights. The size and faintness tests share radius information. Omitting a penalty leaves any other uses of the same measurements intact.

We grouped voting bins with identical memberships. For each objective their sum before excluding conflicts is an upper bound on the attainable score. We retain equal maxima and break ties using angular residual, offset residual and then grid order. Tests compare grouped results with the ungrouped solver, including all observed development backgrounds for geometry and the full score.

## Development

Use the first 90 fitting windows of 066, one simulated path per background and six shuffled blocks of the 15 pilot conditions. Each path has six Gaussian doubles. The same generated image goes through all nine objectives. Each original image is also scanned without adding light. This paired stress test measures correct line localization before applying a score cutoff. No development variant was eligible to replace the two preselected rankings on tile 089.

For each omitted component report gains and losses separately. Pointwise conservative paired intervals assume independent windows and are descriptive. The omission comparisons share a common reference and do not control familywise error. The bright and faint groups are artificial and do not represent a source population. No catalog information enters the pair weights.

## Fresh field

[Archive provenance](../results/strip089.json) covers 12,288 of 20,480 rows of each of the 089 science and weight images plus a circumscribing ACS catalog query. Each downloaded byte range has its own digest. Only the reconstructed prefixes were analyzed. The archive's time-varying catalog header is excluded from the catalog body hash. [Registration](../results/registration089.csv) used 30 isolated ACS positions. The science and weight frames were compared on a 5 × 5 grid. A positive, finite weight is required along with the original science and bright-object masks. The mask had already excluded every invalid weight encountered. The weight plane is a validity check, not a variance model.

The [partition file](../results/fields089.json) records 512 × 512 windows with at least 98% usable area. Origins are spaced 576 pixels apart with a column left empty between roles. No repeated window, overlap or crossing of role bands is permitted. Catalog cones are separated from 066 and 069 by more than 459 arcsec. Pixel noise is estimated within each image and comparison stamp. The previous tile-wide aperture threshold is unused.

1. **Calibration** uses one perturbation per distinct window in the left band. Add independent Gaussian noise with standard deviation 5% of the window's robust pixel scatter. This retains much of the original structure but does not reproduce the acquisition process. Repeating the same windows would add little independent information.
2. **Alarm audit** scans unmodified middle-band windows. A score alarms if (1 + number of calibration scores at least as high) / (1 + calibration count) ≤ 0.05. With 154 calibration fields the score must strictly exceed the seventh largest calibration score. Ties can produce different achieved rates. No threshold or candidate selection is learned from this band.
3. **Control check** compares means of source counts, valid pairs, four pair-separation bins and the two maxima. Each absolute difference must be at most the larger of 20% of the observed mean and 2.58 pooled standard errors of the difference, computed as the square root of the sum of squared standard errors. This coarse check does not validate the tails. If any mean fails, the injection band stays unopened.
4. **Alarm equivalence** requires both marginal 95% exact intervals to contain 5% and a paired conservative 95% interval for similarity minus geometry strictly inside ±2 percentage points. The interval subtracts endpoints of separate 97.5% exact intervals on the two discordant categories. Equivalence cannot be demonstrated with this strip alone. Even zero discordance among 180 windows yields ±2.405 points. The secondary block sensitivity check resamples the observed windows in groups of up to four by four with fixed thresholds. It does not replace the primary criterion.
5. **Path check** uses the right band only after the mean check passes. It contains 150 distinct backgrounds assigned to ten shuffled blocks of 15 conditions. Only the two fixed methods are compared. The point-spread function is a surrogate from 066 development stars, using the nearest five kernels at corresponding pixel coordinates folded into the development band. This avoids deriving the source model from test pixels but misses true spatial PSF variation. Report thresholded recovery only as exploratory if equivalence fails. Count every trial, including unresolved cases.

## Replay

Install requirements.txt and requirements-research.txt. The offline test suite uses the published tables. Raw replay requires the existing 066 science image, reference and mask files from the [earlier audit](council_review.md). Use a scratch checkout for regeneration. No results from the original pilot or the original 069 strip are recomputed.

```sh
python -m src.components
python -m src.strip089
python -m src.prepare089
python -m src.transfer089 controls
python -m src.transfer089 injections
python -m src.plan_alarms
python -m src.component_report
python -m pytest -q -rs
```

In a published checkout, keep both original timing records for a hash-identical replay. To retime from scratch move the two benchmark JSON files aside in a separate scratch checkout first. Run python -m src.components --benchmark before the development scan and python -m src.transfer089 benchmark after preparing 089. The latter command refuses to overwrite a timing record. The injections command enforces control agreement. Skip it if the mean check fails. A fresh benchmark changes timing hashes and the cache key. Timings depend on host load.
