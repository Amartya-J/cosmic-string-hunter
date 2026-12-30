# Foreground subtraction can erase compact doubles

The frozen four-component fit reduced held-out foreground RMS for 27 of 27 external COSMOS galaxies. In the 21 with injection clearance, the same fit retained a median 12.5% of the matched amplitude of centrally placed doubles and 87.1% after translating those doubles by two galaxy scale radii. A smaller foreground residual alone is therefore a poor selection criterion for this compact-double search. [Illustrated manuscript pages](../paper/figures/external_transfer_appendix.pdf)

## What was held out

The original fitter and primary comparator were frozen at commit `32a0fe0`. The [cohort and endpoints](../configs/galsim_transfer.json) were committed at `2dfeda8` before scoring the external images. The [forecast protocol](../configs/galsim_response.json) was recorded at `3ba183e` before examining the comparison. The [buffered test](../configs/galsim_guard.json) is a later sensitivity check, specified before running that check. Per-galaxy light parameters were estimated on training pixels, as they would be for a new galaxy. The architecture, point-spread approximation, previous acceptance cutoff and fitting rules stayed fixed.

We used all 100 entries of the pinned GalSim F814W example catalog. These are processed, deblended examples from the same HST survey. For each, we used its catalog radius as an external covariate and the geometric stamp center. The catalog radius itself comes from imaging, so this evaluates a pipeline with catalog information available. The previous and reserved tile footprints excluded 27 galaxies. Another 46 lacked the required central and reference block geometry, leaving 27 in 18 sky cells. Six of those lacked clearance for at least one injected position. There were no numerical fit failures. The table of exclusions retains all 100 catalog IDs. The selected stamps and the original three development galaxies occupy disjoint sky. This convenience sample is unsuitable for estimating survey prevalence. [GalSim catalog documentation](https://galsim-developers.github.io/GalSim/_build/html/real_gal.html) · [Pinned upstream files](https://github.com/GalSim-developers/GalSim/tree/a45bc61f4a663b890f8064c05d894aef0a836fe2/examples/data) · [Cohort inventory](../results/external_inventory.csv)

## Fit quality and overfitting

Both primary models fit alternating 4 × 4 pixel blocks, swap the blocks, and pool the squared central residual block means using block counts. The within-galaxy median improvement was 68.0%. Dropping one occupied sky cell at a time gives median improvements of 63.9–69.3%. Only two galaxies passed the existing peak threshold with four components on both halves; none passed with the original single ellipse. Correlated adjacent pixels and reuse of one reduction limit this test.

A separate comparison held out alternating 12 × 12 pixel squares and removed two edge pixels from every side of each training square. It compared one and four components using a common optimizer, so its one-component comparator also differs from the original ellipse. Four components improved 22/27 galaxies, with median improvement of 29.4%. Five worsened. The change in median between experiments cannot be attributed solely to the buffer. This test measures spatial extrapolation within individual stamps and does not replace repeat-exposure validation. [Per-fold measurements](../results/external_subtraction_folds.csv) · [Buffered comparison](../results/external_guard.csv)

## Throughput of an injected double

Both images of a pair were circular Gaussians of width 2 native pixels, separated by 10 pixels (0.30 arcsec), with a peak per image of five catalog sky-noise standard deviations. We generated no extra photon noise and changed only the pair midpoint between arms. We fitted pixels from the same observed stamp with and without the added template. For known template T and refitted residual change ΔR, retained amplitude is Σ(T ΔR)/Σ(T²), pooling the held-out pixels from both folds. A frozen, unaltered fit would return exactly one. This measures template suppression, not a probability of detection, total aperture flux, a physical string simulation, or a search-level false-alarm rate.

| Median retained amplitude | Centered pair | Offset pair | Median within-galaxy difference |
|---|---:|---:|---:|
| Single ellipse | 69.3% | 95.0% | 27.4 points |
| Four components | 12.5% | 87.1% | 68.1 points |

All 21 galaxies retained more amplitude off center. The four-component paired difference was 67.0 points in one geographic half (10 galaxies) and 68.2 points in the other (11). Omitting each occupied sky cell in turn gives 64.7–68.2 points. Five raw centered responses were negative, meaning the fit changed more than the injected template in that direction. Such values are retained. The most extreme measured case was −230.2%. These ranges describe sensitivity to grouping and are not confidence intervals. [Per-galaxy data](../results/external_subtraction.csv) · [Complete grouped summaries](../results/external_summary.json)

## Predicting suppression before injection

For each training-only four-component fit, we formed the model derivative matrix on train and held-out pixels. In the train matrix we removed columns at parameter bounds, scaled the remaining columns by their training norms, and used a relative singular-value cutoff of 10⁻⁶. The held-out forecast is Tₕ − Jₕ Jₜ⁺ Tₜ (with the matching column scaling). No information from the nonlinear injection refit enters that forecast. This is a local approximation, so large parameter changes, transitions between solutions and residual curvature can invalidate it.

| Mean absolute throughput error | Centered | Offset |
|---|---:|---:|
| Local derivative forecast | 22.3 points | 1.9 points |
| Median of other sky cells, same arm | 26.3 points | 11.2 points |
| Assume the full double survives | 93.9 points | 14.5 points |

Median absolute forecast errors were 8.8 points centrally and 1.6 points off center. Measured-versus-predicted rank correlations were 0.734 and 0.966. For galaxy 114235 the forecast was +13.2% centrally, versus the measured −230.2%. That failure rules out treating the central forecast as a correction factor for individual sources. Both geographic halves showed smaller mean absolute error for the off-center forecast than for the other-cell median. [Individual forecasts](../results/external_response.csv)

## What this adds

Brault & Gavazzi studied deflector subtraction bias and the dependence of lens recovery on geometry. He et al. fitted multi-Gaussian lens light jointly with lensed source light. Pueyo used perturbation theory to predict self-subtraction in high-contrast imaging. Christiansen et al. already searched COSMOS for cosmic-string-like pairs. The contribution here is the locked, paired HST benchmark connecting spatial fit quality, positional signal suppression and held-pixel throughput forecasts for this particular foreground fitter. Establishing priority for that exact benchmark would require a broader review. The practical next experiment is to compare masked or simultaneous foreground-and-double fits on new images, with blind candidate positions and the full search repeated on negative controls. [Brault & Gavazzi](https://arxiv.org/abs/1411.1265) · [He et al.](https://arxiv.org/abs/2403.16253) · [Pueyo](https://arxiv.org/abs/1604.06097) · [Christiansen et al.](https://arxiv.org/abs/1008.0426)

## Replay

Use the normal project research environment. Fetch the three pinned FITS files; the analysis checks their SHA-256 values and the two frozen fit modules before scoring. Generated intermediate rows are written to results/.

```sh
mkdir -p data/raw/galsim_example
for name in real_galaxy_catalog_23.5_example.fits real_galaxy_catalog_23.5_example_fits.fits real_galaxy_images.fits; do
  curl -fL "https://raw.githubusercontent.com/GalSim-developers/GalSim/a45bc61f4a663b890f8064c05d894aef0a836fe2/examples/data/$name" -o "data/raw/galsim_example/$name" || exit 1
done
python -m src.galsim_transfer
python -m src.galsim_response
python -m src.galsim_guard
python -m src.galsim_summary
python -m unittest discover -s tests -p test_galsim_transfer.py
python paper/external_transfer_appendix.py
python paper/build.py
```
