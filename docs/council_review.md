# Cosmic String Hunter | Research audit, 22 December 2026

Four internal AI reviews and two supplied critiques were checked against [pilot b939bfd127ee](https://github.com/Amartya-J/cosmic-string-hunter/tree/c192106cc2e954222b40100b63e54fe41217765e). The supplied critiques overlap extensively. They are leads for verification, not independent peer review.

**Conclusion.** The large difference in simulated recovery persists after matching empirical alarm rates in the saved outputs. The methods also differed in how they chose compatible pairs and broke ties. We cannot yet attribute the difference to image similarity alone or infer real-sky sensitivity, a detection or a tension bound.

## 1. What survives an equal-alarm comparison?

Use all 750 injections across 279 sky windows. The 567 trials with at least two resolved doubles are a conditional subset. A score alarm on an injected image counts as a recovery only if the winning path also passes the localization and support checks in [the full score specification](scoring.md).

| Pilot measure | A · Geometry | B · Similarity |
|---|---:|---:|
| Original observed alarms | 1/80 | 6/80 |
| Correct localization regardless of score | 201 | 344 |
| Score passes regardless of location | 45 | 515 |
| Both pass at frozen settings | 2 | 342 |
| Both pass at 4/80 observed alarms, retrospective | 4–7 | 342 |
| Mean localized recovery over 0–5% alarms | 0.25% | 44.80% |
| Mean score-only sensitivity over 0–5% alarms | 6.80% | 63.23% |

[Full empirical curves](../results/review_curves.csv) include the origin and all distinct score groups, descending. Join tied groups linearly, equivalent to expected random acceptance of a fraction at the boundary. A vertical step allows several recoveries at the same alarm count. Geometry includes four localized trials at scores ≥13 and seven at ≥12. Both alarm on four controls. At the upper endpoint the difference is **44.67 percentage points** (10,000 paired window bootstrap draws, central 95% range 40.62–47.83). Neither choice is a new operating threshold.

[Resampling](../results/review_curves.json) keeps all injections from each sampled window and resamples the 80 observed controls separately, pairing both methods throughout. The mean is partial area divided by 0.05. The raw localized areas are 0.000125 and 0.022400. The calculation reuses the controls to describe these curves. One control spans 1.25 percentage points. A 1% comparison would rely on interpolation. The bootstrap cannot represent unseen extreme controls, dependence between nearby windows, trial selection or variation between tiles. There is no survey prevalence to justify a precision claim.

[Original calibration check](../results/review_statistics.json) shows 999 perturbations from 205 windows, with exceedances from just 11 and 12 distinct windows. Resampling whole calibration windows while holding the evaluation fixed gives central 95% ranges of 12–25 for A's cutoff and 1.340–1.665 for B's. The corresponding alarm ranges are 1–4 and 2–8. The observed paired difference of +6.25 points has a conservative interval of −5.32 to +16.85 points. Exact McNemar p = 0.125 does not establish equivalence. Seven of 15 previous within-cell bootstrap difference intervals collapsed. The supplement supplies conservative pointwise alternatives.

A needed 19 disjoint pairs, hence at least 38 detections. Its two successes had only six and five true supports. Excess support came from other edges. The fixed grid also cycles 15 conditions through 279 windows, with a shared factor of three. Randomize and balance assignment by sky block in a future experiment.

## 2. Pair ordering and image masks

[Counterexamples](../results/review_search.json) demonstrate a greedy score of 1 versus an attainable 1.5, a mask leak under bilinear interpolation and a 1.56 arcsec tie in fitted offset. The [new implementation](../src/search_candidate.py) uses exact general-graph matching for both objectives. A source can appear on either side of a pair, so a bipartite solver would require an unjustified partition. It also checks all interpolation contributors and uses explicit tie rules.

[Reversing pair rows on 100 fitting windows](../results/review_order.csv) changed 18 A scores and no B scores, but changed the selected line in 93 A and 61 B windows. In 58 and 17 windows respectively, the change exceeded 6° or 0.6 arcsec after accounting for normal reversal. The prototype changed zero scores and zero lines in these tests. It remains uncalibrated.

## 3. Which astrophysical explanations hold up?

- Faint paths had 69/250 trials with two resolved doubles, four with two true B supports, one localized and zero recovered. A lower alarm threshold alone would leave 249 misses. At 0.2 arcsec all 50 bright trials resolved two or more doubles, yet only two had enough support. A blanket centroid-merging explanation fails. The 0.2 arcsec minimum measured separation also needs investigation.
- At 3.2 arcsec 99 trials had sufficient B support and passed the cutoff, but only 50 localized. The farthest possible nominal image center is bounded by hypot(184, 25 + 0.98 × 3.2/0.03) = 225.022 pixels from the center, leaving over 29 pixels in the 512-pixel window. Loss of an entire image center over the edge is ruled out for this grid. This does not guarantee intact wings or good masks.
- The [simulator](../src/inject.py) maps both sides of the line separately before convolution, allowing a grazing source to be truncated. Six Gaussian sources per central track, fixed splitting, uncalibrated brightness and independent added photon fluctuations make this an algorithm stress test. A uniform-density check gives only 0.046–0.730 selected centers per nominal 10.08 arcsec strip. See [physics and noise](physics_review.md). Benchmark tensions depend on geometry and the physical string model. No grid point is an observational exclusion here.

### Direct test of the wide-separation drop

[100 new simulated paths](../results/review_wide.csv) used the 100 fitting windows, 50 development-band PSF stars, six pairs at 3.2 arcsec per image and alternating brightness 300 and 900. Every truth center was at least 38 pixels inside the image. We kept the same detected sources in all comparisons. No alarm threshold was used.

| Before score threshold | Pilot order | Reversed order | Revised matching and tie rules |
|---|---:|---:|---:|
| Geometry localized | 22 | 13 | 35 |
| Similarity localized | 56 | 32 | 62 |
| Similarity median absolute offset error | 0.492″ | 0.707″ | 0.381″ |

Reversing only the pilot edges changed 30 similarity localization decisions with unchanged scores (within 1e−12). All 100 pilot B winners had at least two true supports. In original order 36 missed the offset criterion and 12 missed angle, with four failing both. The revised B gained nine and lost three relative to original order. This isolates a traversal problem in the pilot. The candidate changed multiple features, so we cannot credit any individual change for the six net gains. The earlier 750 trials remain untouched.

## 4. Catalog and detector corrections

| Comparison | Change in detections | Change in unmatched | Net full matches | Net selected matches | Net complete pairs |
|---|---:|---:|---:|---:|---:|
| 066 check, raw to 7 × 7 cut | −926 | −920 | −6 | −4 | 0 |
| 069 strip, raw to 7 × 7 cut | −745 | −728 | −17 | −7 | −2 |
| 066 check, 7 × 7 to extra aperture | −832 | −801 | −31 | −7 | −4 |
| 066 fit, plain to masked ring | +90 | +86 | +4 | +2 | +2 |

- The [selection code](../src/selection.py) uses the 7 × 7 cut as its retention baseline. Fit retention is 35/38 (92.1%). The alternative raw count ratio is 35/39 (89.7%). The [fixed check result](../results/selection_summary.json) is 72/114. Applying the same selection to the reference gives **71/96**, correcting the reviewers' 72/96. Selection was explored repeatedly, so treat all 293 windows as development.
- The masked ring admitted 96 detections and lost six. Dividing the net match gain by the net detection gain does not measure the precision of the additions. Unmatched objects can be real. A complete reproduction of the full catalog would match the selected subset at 43.4% and 34.8% on these two samples. Those fractions are not ceilings for a selection-aware detector. [SEP on fit data](../results/development.json) produced 4,925 detections, 872 full matches, 406/544 selected galaxies and 22/58 complete pairs. It did not proceed to independent comparison.
- [069](../results/validation_069.md) used 8,192 **image** rows by design, not a catalog pagination limit. Filtered pair recovery went from 66.7% to 67.4% while peaks rose from 44.7% to 61.8%. Crowding as the cause remains unproven. The frozen cut corresponds to 2.34 local scatter units on 069 versus 2 on 066. Its weight map is missing. For 066, 25 alignment positions, zero lost usable pixels out of 50,462,127 and 25 additional signal-to-noise rejections are separate quantities.
- A [noise audit](../results/review_noise.json) found that 82 of 499 blank-aperture centers for the later filter were on test windows and 24 on observed controls. This shared estimate limits independence for the later detector comparison. It does not demonstrate label leakage in the original scan.
- [500 controlled images](../results/flux_summary.json) used one single source and four double separations per fitting window. At fixed injected positions, compare estimated six-pixel aperture flux with known isolated target flux. Removing neighboring detections from a 10–12 pixel ring raised mean absolute fractional error from 13.57% to 17.04% at 8 pixels (+3.47 points, paired 95% range +1.86 to +5.08), but reduced it from 14.00% to 11.53% at 11 pixels (−2.47, −4.48 to −0.45). Only one extra double was detected in aggregate. The five conditions reuse the same sky. The sources have no added photon noise. Keep the current detector.

## 5. Coverage and chance associations

[Fourteen overlapping queries](../datasets/supplement.json) added coverage for all 149 previously uncovered fit galaxies. Across 544 positions, 426 have unique reciprocal 0.5 arcsec associations in [COSMOS2020 CLASSIC](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos2020c_colDescriptions.html). Only 11/58 pairs have two, including 0/23 at or below 1 arcsec. Just 47/106 distinct pair members matched uniquely versus 379/438 other galaxies. Pair members share selection and environment, and the uniqueness rule can itself disqualify close neighbors. Squaring the overall single-object rate is an invalid independent null. The [flags audit](../results/review_selection.json) also shows that the ACS flag cut reduced the available pairs from 104 to 58. Flagged objects need inspection.

[Offset controls](../results/review_offsets.json) translated the ACS reference by 10 arcsec in 12 directions, retaining the inner 79 arcsec of each original cone. There were 245/319 real-position associations versus 7–16 per displacement (mean 11.08). This checks background coincidence scale, not the false-match probability of any galaxy. Median east offsets of matched objects range from −122 to −99 milliarcsec. Check an independent frame before applying any adjustment.

In the south cone the northeast quadrant has 10/36 unique associations versus 54/64 elsewhere. Over the entire cone 95/136 CLASSIC rows in that quadrant have FLAG_COMBINED = 1 versus 149/832 elsewhere. The flag combines coverage and image quality. The alignment is suggestive, with no causal attribution. Retain missing data explicitly. Require higher-resolution colors or independent exposures before interpreting a pair.

## 6. What a fresh comparison needs

1. Freeze the prototype after a component ablation on development data. Hold the detector, admissible graph, matching solver and grid fixed while adding correlation, flux, size, orientation, residual and faint penalties separately. Include a comparison to the [COSMOS search](https://arxiv.org/abs/1008.0426).
2. Use disjoint sky blocks, independent training-only noise and PSF estimates, local aperture calibration, weight maps, registration checks and explicit mask strata. Add real mergers, halos, spikes and artifacts as negatives. Validate Sérsic profiles and galaxy stamps, calibrated brightness, correlated added noise and partial images before interpreting completeness.
3. Prespecify a paired alarm-equivalence margin, randomized boundary policy and sample size based on discordant controls and spatial dependence. At 5% per window, 90,000 windows would produce about 4,500 alarms in expectation. A survey must define a track-level false-alarm budget and account for multiple searches. Do not use the 80 controls again for confirmation.
4. Preserve the pilot paper as a dated draft. Resolve human authorship, data and software citations and environment capture before submission. Related work includes [the HST archive search](https://arxiv.org/abs/0908.0602), [CSL-1 follow-up](https://arxiv.org/abs/astro-ph/0601494), [ACS image processing](https://arxiv.org/abs/astro-ph/0703095) and the [archive and catalog references](../datasets/README.md).

## Replay

Install both requirements files. Run these from the repository root. The results contain synthetic injections on observed sky. No command here changes the pilot scores.

```sh
python -m src.review_statistics
python -m src.review_curves
python -m src.review_search
python -m src.review_selection
python -m pytest -q -rs
```

With the [catalog cache](../datasets/README.md), run python -m datasets.shift_check. With [verified 066 inputs](../results/selection_066.md), run python -m src.review_noise and python -m src.review_permutation. Run python -m src.flux_probe (includes timing), then python -m src.review_wide --benchmark and python -m src.review_wide. Timing metadata vary by host.
