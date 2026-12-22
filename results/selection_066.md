# Galaxy selection on ACS tile 066

**Keep the existing detector for now.** In 193 development windows, the new rule reduced the number of detections without any catalog counterpart by 801 (21.4%). It also lost four complete close pairs. Only 17.0% of the retained detections matched the selected galaxy list, well below the 80% goal. An unmatched detection may still be real.

| 193 check windows | Original aperture cut | New aperture cut |
|---|---:|---:|
| Detections | 5,671 | 4,839 |
| Selected galaxies matched | 829 / 1,007 | 822 / 1,007 |
| Selected galaxy recall | 82.3% | 81.6% |
| Detections matching selected galaxies | 14.6% | 17.0% |
| F1 against selected galaxies | 0.248 | 0.281 |
| Detections without a full-catalog match | 3,743 | 2,942 |
| Close pairs with both members matched | 76 / 114 | 72 / 114 |

Each method used one-to-one assignments within three pixels. The results compare the same reference objects, including pairs separated by 0.2–1.6 arcseconds. The new method retained 72 of the original 76 complete pairs and gained none. The earlier paper used the **full** catalog for F1. This table uses the selected galaxies in both the numerator and denominator.

The match fraction increased by 2.37 percentage points (95% paired window interval +2.10 to +2.63). Recall decreased by 0.70 points (−1.34 to −0.20). The fraction of complete pairs changed by −3.51 points (−9.64 to 0.00). These percentile intervals use 4,000 paired window draws. [Resampling 30 spatial blocks](selection_intervals.json) gave a similar result. Neither method captures uncertainty across tiles or from selecting the rule.

## Why four pairs disappeared

Three rejected detections account for all four pairs. Two belong to the same three-galaxy group, so rejecting them breaks three pairs. The table shows flux in image units for those detections at their original positions. The fixed flux cutoff was 0.1083. Each object also fell below its local noise threshold.

| Window | Query row ID | Flux using the 10–12 pixel ring | Flux using the whole window median | Local noise threshold |
|---|---:|---:|---:|---:|
| 136 | 13895 | −0.0112 | 0.4628 | 0.1182 |
| 136 | 13928 | 0.0440 | 0.3925 | 0.1154 |
| 275 | 19189 | 0.1016 | 0.3892 | 0.1219 |

The two rejected galaxies in window 136 are separated by 0.302 arcseconds, about ten pixels. Light from one can enter the ring used to estimate the other's sky. A window median can also leave unrelated diffuse light in the aperture. This post hoc comparison diagnoses sensitivity to the background estimate. It does not establish which estimate is correct. The frozen results above still use the ring. See [all 114 pairs and original centroid measurements](selection_pairs.csv).

## What the weight map changed

The [IRSA 066 weight map](weight_archive.json) matched the F814W science grid to within 0.000001 pixel across 25 locations. The original mask already excluded all nonpositive or nonfinite weights within the 50,462,127 usable check pixels. The noise threshold removed 25 detections beyond the brightness and aperture requirements. The combined change cannot be attributed to the weight map alone.

For each aperture we summed the reciprocal weights and took the square root. We scaled this noise estimate by the robust scatter of background-subtracted blank flux divided by that estimate. At the selected radius the scale factor was 1.356 from 3,187 blank measurements. The factor accounts empirically for noise correlations and background estimation within these windows.

## How the rule was selected

Only the first 100 development windows supplied calibration measurements and thresholds. We estimated a magnitude-26 aperture flux by scaling measurements of selected galaxies at catalog magnitudes 25–26 to magnitude 26 and taking their median. This is an empirical proxy for a brightness cut. The [archive catalog](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html) has its own selection and photometry.

None of the [first 27 rules](selection_strict.csv) retained both 80% of selected galaxies and 90% of previously complete pairs. We then kept the original 7 × 7 cut and tried [90 additional combinations](selection_grid.csv) on the same 100 fitting windows. Eleven qualified. We maximized F1 against the selected galaxy list. The [frozen choice](selection_lock.json) adds a six-pixel circular aperture with a minimum flux of 30% of the estimated magnitude-26 flux and at least one local noise unit. It matched 439/544 galaxies and retained 35/38 previously complete pairs in fitting.

![Galaxy recall versus retained baseline pairs. The shaded region meets both fitting criteria.](selection_fit.svg)

The other 193 windows had already appeared in earlier development work. This is an exploratory check. We replayed the prior counts for every window before comparing methods. Applying the same cuts to catalog positions as well reduces the denominator to 959 galaxies and 96 pairs. It gives 817/959 galaxy matches and 71/96 complete pairs. The smaller denominator cannot establish an improvement over the original 114 pairs.

**Next experiment.** Compare a background estimator that excludes nearby sources against the original ring on the 100 fitting windows. Measure losses by separation and group membership. Keep the current check results fixed. No new path search, false-alarm calibration or claim of cosmic string evidence follows from this study.

## Reproduce

Run in a separate checkout after installing both requirement files. The offline audit reads [the per-window table](selection_check.csv), verifies the original counts and recomputes [the intervals](selection_intervals.json). The [summary](selection_summary.json) includes all denominators.

```sh
python -m src.selection_audit
python -m src.selection_plot
python -m pytest -q tests/test_selection.py
```

For image-level replay, use the frozen 066 science image, original processed mask and published Parquet tables. If needed, run the original archive and ingestion commands in a separate directory and copy only the raw science FITS and processed mask into the corresponding locations. Keep the published configuration and tables unchanged. Reserve 10 GB for one tile with its weight map.

```sh
python -m src.weight_archive
python -m src.selection
python -m src.selection_pairs
python -m src.selection_audit
```

The code verifies both weight file hashes, the science image, development partition, registration and previous detector counts. The original 069 validation, calibration and final path results are unchanged.
