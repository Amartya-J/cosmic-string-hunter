# What the new Hubble field showed

**22 December 2026 · COSMOS ACS F814W · Internal methods study**

Image similarity localized 79 of 150 simulated paths on new sky. Geometry localized 57. After applying the calibration cutoffs, the counts were 77 and 1. The alarm-rate comparison failed its predeclared requirement. Most of the apparent gap in recovery appeared at the score cutoff. The study does not establish superiority at equal alarm rates or provide evidence of a cosmic string.

[Study protocol and replay](transfer_protocol.md) · [Score equation](scoring.md) · [Machine-readable summary](../results/component_report.json) · [Previous review](council_review.md)

## 1. Isolating each term on development sky

Each of 90 tile 066 fitting windows supplied one simulated path and one unmodified background. The detector, matching solver, line grid and tie policy remained fixed. Each objective had to return a line within 6° and 0.6 arcsec with two correct injected pairs. The comparison below is before thresholding.

| Objective | Localized / 90 | Full score alone succeeded | Variant alone succeeded |
|---|---:|---:|---:|
| Full similarity | 50 | 0 | 0 |
| Without correlation | 50 | 0 | 0 |
| Without flux ratio | 50 | 0 | 0 |
| Without size difference | 50 | 0 | 0 |
| Without orientation | 49 | 1 | 0 |
| Without residual penalty | 50 | 0 | 0 |
| Without faint or unresolved penalty | 48 | 2 | 0 |
| Correlation alone | 39 | 12 | 1 |
| Geometry | 23 | 27 | 0 |

[Paired results](../results/component_fit.csv) show no decisive single ingredient. Removing correlation preserved all hit flags, yet changed the selected line in 35 of 90 injected and 51 of 90 observed windows. The score distribution also changed. The limited sample, common information in the factors and uncalibrated variant thresholds prevent a finding of redundancy. The original full score and geometry had already been chosen for the transfer check.

## 2. The fresh-sky comparison

[Tile 089](../results/strip089.json) adds 12,288 rows of Hubble science pixels and corresponding weights. A separate ACS query returned 33,947 rows, including 12,329 unique positions within the trimmed strip. These positions include stars and flagged objects. The 30 registration checks had a median offset of 0.098 pixel and a maximum of 0.917. The 484 windows are disjoint. No previous 066 or 069 field entered the evaluation sample.

| Phase | Geometry | Full similarity |
|---|---:|---:|
| Cutoff from 154 separate calibration windows | >20 pairs | >1.7868 score |
| Alarms on 180 unmodified windows | 6 (3.33%) | 3 (1.67%) |
| Marginal exact 95% interval | 1.23–7.11% | 0.35–4.79% |
| Correct localization on 150 injected images | 57 | 79 |
| Score passes on injected images | 5 | 98 |
| Both criteria pass on the same image | 1 | 77 |

[Observed alarms](../results/alarms089.json) overlapped once. The paired difference was −1.67 percentage points with a conservative 95% interval from −6.85 to +3.68. The required range was −2 to +2 points and both marginal intervals had to contain 5%. Neither condition held. The original mean checks all passed, allowing exploratory injections. They did not establish tail agreement. For example, the 95th percentile of eligible pair counts was 929 in calibration and 561 on observed controls.

[Injection results](../results/injections089.csv) show why the geometry baseline failed. Its cutoff requires 21 disjoint pairs, hence 42 detections. **126 of 150 images lacked 42 detections**, including 55 of the 57 correctly localized paths. The only geometry recovery scored 28 with five true supports. Full similarity had at least five correct supports in 70 of its 77 recoveries. It missed 49/50 faint paths and 29/30 at 0.2 arcsec. A total of 128 full-score winners had multiple maximizing bins. The tie rule is still consequential.

## 3. What produced the observed alarms?

A post hoc examination of all [eight windows](../results/alert_windows089.csv) reconstructed [every selected pair](../results/alert_pairs089.csv) for the nine alarms. Pixel coordinates in the pair table are relative to the window origin in the window table. The six largest eligible pair counts in all 180 windows, from 892 to 4,346, were exactly the six geometry alarms. One window triggered both methods. All eight windows lie in the five highest-x columns (8/84 versus 0/96 elsewhere). Those columns were identified after reviewing the results. No field was excluded.

The strongest similarity alarm, window 168, scored 4.936. The image shows a narrow streak across its top. We fitted a line to peaks in 45 column groups within the visually chosen top 110 rows. A robust line estimate retained 44 groups within four pixels for a least-squares refit. The fit used image intensities independently of the selected pair coordinates. All 20 endpoints of its ten supporting pairs are within **1.014 pixels** of this [single ridge](../results/ridge089.json). This suggests fragmentation of one image feature. Its physical source requires separate exposures to establish. No other alarm has been declared a lens. Reproduce the mosaic with `python -m src.inspect089` and the attribution with `python -m src.support089` after preparing the strip.

## 4. Independent internal review

Three separate AI checks examined calibration, simulation and the component experiment. These are computational checks, not external scientific peer review.

- **Calibration and spatial dependence.** Reviewers reproduced the alarm counts and the spatial gaps. A [paired resampling check](../results/sensitivity089.json) with the observed set fixed returned 3–11 geometry and 2–12 similarity alarms over the central 95% of 10,000 calibration draws. The similarity-minus-geometry count ranged from −4 to +6. The calculation ignores spatial dependence. A second check resampling 18 observed spatial blocks at fixed cutoffs gave a difference range of −5.79 to +1.14 points. Both checks are conditional.
- **Injection validity.** Independent row checks confirmed all 150 decisions and exposed the 42-detection constraint. Both methods use the same Gaussian paths and a surrogate stellar kernel from 066. This is a transfer test with artificial source brightness and noise. Fixed splitting, shared kernels, forced six-pair tracks and low sensitivity to faint sources preclude completeness or tension claims.
- **Implementation.** A [second traversal](../src/replay_components.py) using a different upper bound produced a byte-identical 180-row development table. It shares the detector and matching solver. Independent checks reproduced all 810 localization flags and found the change in fitted lines despite unchanged binary labels. The experiment cannot establish a unique best weighting.

## 5. Decision and next experiment

Keep the current results fixed. A geometry baseline should account for how many admissible pairs the window offers. On separate development sky, compare raw counts with counts calibrated within predeclared crowding bands, require support spread along the inferred line, and include streaks, halos and mergers as negative controls. Preserve the 089 strip as an audit record. Any new rule needs other validation fields.

The 180 controls cannot verify this tolerance even with perfect agreement. In an [illustrative planning simulation](../results/alarm_design.json) of independent paired windows at true marginal rates of 5%, a 5% discordance rate required about 3,000 windows on the tested grid for an 85% chance of passing both criteria. At 8% discordance, 4,000 achieved 77% and 6,000 achieved 91%. The simulation holds thresholds fixed and ignores sky correlations. A future design should randomize roles across separated spatial blocks and plan sample size with realistic clustering and calibration error.

Reproduce auxiliary summaries with `python -m src.transfer_sensitivity` and `python -m src.plan_alarms`. The data source is the [COSMOS ACS archive at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/). See [data credits](../datasets/README.md).
