# How we test the search on Hubble images

**Real data.** The [COSMOS ACS archive](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/) supplies F814W science images in FITS format. The project uses image pixels with their original background, noise and astronomical sources. The reference catalog helps register the images and mask bright sources. Raw files stay read-only. See [066 inputs](../configs/run_config.yaml) and [089 inputs](../results/strip089.json).

**The known answer.** We take a 512 × 512 pixel window (15.36 arcsec across), choose a line and place six artificial galaxy profiles along it. The simulator maps the light to opposite sides, blurs it with a kernel measured from stars and draws independent Poisson fluctuations for the added signal. It adds this light to a copy of the window. There is no painted line. The six doubles, simple Gaussian shapes and fixed splitting are deliberate stress tests. They cannot estimate a real string population.

**The search.** The detector starts from pixels and finds local maxima. Eligible pairs have usable image stamps and separations from 0.2 to 5 arcsec. Each pair votes for lines approximately perpendicular to the separation and near the midpoint. Each source can support at most one selected pair. Geometry counts pairs. Similarity also compares the two image patches. The [score specification](scoring.md) gives all weights and tolerances.

**The grade.** After scoring, we compare the winning line to the planted line. Its normal must be within 6°, its signed offset within 0.6 arcsec after accounting for reversal, and at least two selected pairs must match injected image centers within three pixels. A recovery must also pass the score threshold. On unmodified fields we count alarms regardless of whether the cause is known. No real cosmic string is labeled as ground truth.

## A reproducible example

Run `python -m src.hubble_example` with the [066 pilot inputs](council_review.md). It writes the original, added light, combined image and coordinates to data/processed/how_it_works. The first medium-brightness example at 0.8 arcsec is field 10, tile 066, lower array indices (2784, 18560). The displayed panels use the same smoothing and intensity mapping. The input and output angle of the normal were 5.447° and 8°. The offsets were −0.677 and −0.600 arcsec. The detector found 13 objects before the injection and 25 afterward. It considered 114 valid pairs and found all six simulated doubles. The full score 2.351 exceeded the 1.981 development cutoff for its fold. This is an illustration of a success. It does not represent average performance.

## New test on 90 development backgrounds

Every window was analyzed unmodified, with the previously tested simulated path, and with a new synthetic trail. The two trail types were smooth ridges and ridges whose brightness oscillated along their length. Each type had 45 windows. Trails were placed at random orientations and offsets. These deliberately strong negative controls do not estimate the frequency of trails in the sky.

[Settings](../configs/crowding066.json) were fixed before this run. Group all versions of a window into one of five horizontal bands. Fit cutoffs from the remaining bands' unmodified images. For a nominal 5% target, require (1 + number of training scores at least as high) divided by (1 + training sample size) ≤ 0.05. Bands contain 8–26 windows. These are reused development images. There is no separate confirmation sample in this study.

| Method | Alarms on original sky | Alarms with a trail | Recovered paths |
|---|---:|---:|---:|
| Geometry | 4 | 32 | 0 |
| Geometry with crowding adjustment | 4 | 3 | 3 |
| Similarity | 6 | 90 | 49 |
| Similarity with minimum span | 3 | 4 | 49 |

Every denominator is 90. The geometry adjustment uses a Theil–Sen fit of log(1 + geometric score) against log(1 + eligible pair count) in the training windows. We threshold the residual. This leaves the winning line unchanged. Geometry still misses most paths. The number of possible pairs can itself increase when light is added.

For the span check, project winning pair midpoints onto the tangent of the inferred line. Require at least 1.5 arcsec between the weighted 10th and 90th percentiles. This rejects many narrow streaks because their apparent pairs often span little distance along the inferred string. The gate follows the existing score cutoff with no recalibration. Of four remaining similarity alarms on trail images, one was already an alarm on the original image under this rule. Three were new. The window IDs were 19, 21, 41 and 66 for the four trail-image alarms.

**Decision.** Retain the span check as a research candidate. The six injected pairs deliberately cover a long segment, which favors this check. It could reject shorter or sparse paths. Test those cases and other artifacts on different sky before adoption. The [089 comparison](transfer089.md) has not been re-scored. It remains inconclusive at equal alarm rates.

## Replay

Run `python -m src.crowding_report` and `python -m pytest -q tests/test_crowding066.py` from the repository root for offline checks. See the [scene measurements](../results/crowding_scenes.csv), [individual decisions](../results/crowding_calls.csv) and [fold estimates](../results/crowding_report.json).

For a fresh image replay in a scratch checkout with the 066 science FITS, original mask and reference table, run `python -m src.crowding066 --benchmark`, then `python -m src.crowding066`, then the offline summary. The original and simulated-path winners were reconstructed at their saved winning bins, verifying scores and injected support. The new trails used the full search. The timing run used ten trial groups with separate trail seeds. Timing records vary by host.
