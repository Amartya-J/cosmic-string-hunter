# Can a signal that survives subtraction trigger a blind alert?

The previous experiment measured a compact double at its known position. We now searched each image without its injected midpoint or orientation. At the highest tested brightness, the projected search localized 13 of 21 doubles, versus six for ordinary matching. Neither method crossed the original calibration threshold on any test scene. Projection helped rank the right pose but failed to produce a usable detection at that operating point. [Manuscript illustration](../paper/figures/blind_double_appendix.pdf)

## Locked comparison

The [primary protocol](../configs/blind_double.json) was committed at `6bd86bf` before scoring. Among the 100 GalSim COSMOS example stamps, 27 remained excluded by sky position. Of the 27 previously analyzed galaxies, 24 supplied unaltered calibration stamps and three lacked edge clearance. Of 46 previously unscored objects with insufficient reference-block coverage for the earlier analysis, 21 met the new search requirements, 11 failed the edge check and 14 lacked enough training or sky pixels. No object appeared in both groups. All 21 test objects were scored in every condition. Their 12 spatial cells share survey processing. [Object inventory](../results/blind_inventory.csv)

All trial pairs have observed Gaussian width two native pixels per component, 10-pixel separation, and equal component peaks. For each galaxy the midpoint was drawn uniformly from a five-pixel-radius disk, and orientation uniformly on a half-circle. We held this pose fixed while varying peak brightness (five, ten and twenty times catalog sky RMS). No additional photon noise was generated. The search used only the current image, fixed stamp geometry, catalog scale and noise. It scanned a 5 × 5 grid of midpoints spaced three pixels apart and twelve orientations spaced 15 degrees apart. Known separation, width and proximity to the foreground center make this a restricted blind test. It does not measure survey-wide cosmic-string detection sensitivity.

We fitted the frozen four-component foreground in the disk of radius four catalog-derived scale radii. Ordinary matching correlates the residual r with each compact-double template t. For projected matching, Q contains orthonormal basis vectors for the local foreground derivatives with free parameters. Setting P = I − QQᵀ, the score is (Pt)ᵀr / (σ‖Pt‖) and the amplitude is (Pt)ᵀr / ‖Pt‖². Ordinary matching uses the identity for P. A normalized derivative column is omitted at an optimizer bound and small singular modes are dropped as in the locked response experiment. The sky RMS σ is a scale factor; correlated pixels, source noise, residual structure and the grid search preclude interpreting this score as a Gaussian significance. This is a local linear joint fit around each scene's nonlinear foreground solution. Subspace projection for signal detection is established. The contribution here is its empirical operating-point test on these Hubble stamps. [Scharf & Friedlander (1994)](https://doi.org/10.1109/78.301849)

## What crossed the threshold?

For each method the positive alert cutoff was the 23rd ascending maximum score among 24 untouched calibrators, with strict exceedance. The ordinary cutoff was 81.52 and the projected cutoff was 128.58. Each method flagged 2/24 calibrators. Both methods flagged 0/21 untouched test objects and zero double injections at every brightness. Untouched maximum scores had medians of 15.87 (ordinary) and 24.76 (projected) on calibrators, versus 9.12 and 15.91 on the test stamps. The two cohorts have different selection rules. Current data do not isolate the cause of this shift. [Calibrator scores](../results/blind_calibration.csv) · [Thresholds](../results/blind_thresholds.json)

| Peak / sky RMS | Correct top pose, ordinary | Correct top pose, projected | Median amplitude fraction at truth, ordinary | Median amplitude fraction at truth, projected |
|---:|---:|---:|---:|---:|
| 5 | 2/21 | 4/21 | 0.225 | 0.925 |
| 10 | 4/21 | 7/21 | 0.235 | 0.958 |
| 20 | 6/21 | 13/21 | 0.203 | 0.854 |

A correct pose requires midpoint error ≤2 pixels and orientation error ≤15 degrees modulo 180. A recovery also requires an alert. At strength 20, both methods localized six, projection alone localized seven and neither localized eight. The amplitude diagnostic was evaluated only after recording the blind maxima. It subtracts the amplitude at the true continuous pose in the original image from that in the injected image, then divides by the injected peak. Values are signed and unbounded. At strength five, projected amplitude fractions ranged from −0.305 to 1.213. Results at different brightness reuse the same 21 objects. [Blind maxima](../results/blind_scan.csv) · [Graded poses](../results/blind_outcomes.csv) · [Amplitudes at truth](../results/blind_oracle.csv)

## Single-source challenge and calibration follow-up

The [one-peak control](../configs/blind_elongated_control.json) was specified before its results. Each pair was replaced with a smooth elliptical Gaussian having the same continuous integrated flux, center, orientation and covariance. Its major and minor widths were √29 and 2 pixels. Neither search localized a matched one-peak control at any strength. The original threshold flagged none. This single family cannot represent all foreground contaminants. [Control maxima](../results/blind_elongated_scan.csv) · [Graded controls](../results/blind_elongated_outcomes.csv)

After the original threshold failed, we recorded an [exploratory follow-up](../configs/blind_cell_check.json) at `d4d67ee`. For each omitted spatial cell, we set thresholds using the same rank rule on untouched test stamps in the other cells. Projected cutoffs ranged from 38.07 to 80.60. Ordinary cutoffs ranged from 26.25 to 63.59. The search, winning poses and scoring rules stayed fixed.

| Scene | Ordinary alerts | Ordinary pose-matched alerts | Projected alerts | Projected pose-matched alerts |
|---|---:|---:|---:|---:|
| Untouched | 1/21 | — | 2/21 | — |
| Double, peak 5 | 1/21 | 0/21 | 2/21 | 0/21 |
| Double, peak 10 | 2/21 | 0/21 | 2/21 | 0/21 |
| Double, peak 20 | 4/21 | 1/21 | 6/21 | 3/21 |
| Single elongated source, peak 20 | 1/21 | 0/21 | 2/21 | 0/21 |

All three projected recoveries at peak 20 were double-only on the matched single-source comparison. In two of those galaxies only the projected method recovered the double. It also flagged one additional untouched image. The alarm rates are too sparsely measured to establish an equal-rate improvement. The result calls for calibration on a separately drawn, coverage-matched cohort and validation with real source profiles and exposure noise before interpreting individual alerts. [Every held-cell outcome](../results/blind_cell_check.csv) · [Counts](../results/blind_counts.csv) · [Paired disagreements](../results/blind_summary.json)

## Replay

Use the existing [external data setup](external_transfer.md#replay). The archive bytes and original foreground-fit modules are hash-checked. Run the commands from the repository root.

```sh
python -m src.blind_double
python -m src.blind_control
python -m src.blind_summary
python -m unittest discover -s tests -p test_blind_double.py
python paper/blind_double_appendix.py
python paper/build.py
```
