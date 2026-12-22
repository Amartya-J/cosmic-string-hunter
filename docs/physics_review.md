# Physics referee note

**Retain the pilot as a detector stress test.** The ideal straight, static string relation in [lensing.py](../lensing.py) agrees with [Christiansen et al. (2011), section I](https://arxiv.org/pdf/1008.0426). The frozen data do not support a discovery, a tension limit or an equal-alarm-rate advantage. This is an internal computational review of run `b939bfd127ee`.

## 1. Separate localization errors from missed detections

These counts come directly from [the simulated trials](../results/trials.csv). Each row pools three brightness levels. Read from left to right. “Resolved” requires at least two injected doubles with positional matches. “Supported” requires at least two such doubles on the winning image-weighted path B. “Above cutoff” also requires `tailB <= 0.05`. “Recovered” adds the angle and offset requirements in [assess](../src/inject.py).

| Split (arcsec) | Trials | Resolved | Supported | Above cutoff | Recovered |
|---:|---:|---:|---:|---:|---:|
| 0.2 | 150 | 109 | 9 | 8 | 8 |
| 0.4 | 150 | 115 | 99 | 98 | 98 |
| 0.8 | 150 | 109 | 96 | 96 | 96 |
| 1.6 | 150 | 116 | 99 | 99 | 90 |
| 3.2 | 150 | 118 | 102 | 99 | 50 |
| Total | 750 | 567 | 405 | 400 | 342 |

At 3.2 arcsec, 49 of 99 otherwise qualifying paths fail localization. In [search](../src/search.py), wide voting bands can give identical scores at several offsets. The first maximum wins. Reversing six ideal disjoint pairs can shift the fitted offset from 1.56 arcsec to zero while preserving a score of six. This demonstrates a failure mode. The saved table cannot tell us how often it caused a miss. Test permutation invariance, report tied offset ranges and freeze a localization rule before fresh calibration.

## 2. Isolate the lower separation boundary

At 0.2 arcsec, 109 trials have two resolved pairs but just nine have two supporting pairs. The input split equals the minimum *measured* separation accepted by [neighbors](../src/search.py). All 900 nominal doubles at this split carry the simulator's partial flag. Its two-major-axis criterion is a proxy, not a measurement of duplicated light.

On development sky, record the measured separation, retained flux on each side, eligibility, image score and winning support for each injected pair. Compare sources just below, at and above the boundary. Keep partial and blended cases separate. Use the source width projected onto the string normal when estimating truncation.

## 3. Model how many sources a string would encounter

[Injection](../src/inject.py) forces six Gaussian sources along a nominal 10.08 arcsec segment, with the line within 0.75 arcsec of the window center. The main trials share one splitting and brightness within each path. Using [8,134 selected galaxies over 99.864 square arcminutes](../results/ingest.json), a uniform strip of that length and width 0.2–3.2 arcsec contains just 0.046–0.730 selected centers on average, even treating every selected galaxy as background. This scale check ignores clustering, source extent, incompleteness and redshift.

For a population experiment, simulate longer tracks with realistic impact parameters, source positions, sizes and redshifts. Draw the separation from the distance ratio for each background source. Include windows with zero or one double. Report unconditional recovery separately from recovery given two resolved pairs. See [Christiansen et al., section III](https://arxiv.org/pdf/1008.0426).

## 4. Validate the added light and its noise

The observed sky retains its noise correlations. The added light uses independent pixel Poisson draws with 40 simulated quanta per local noise unit. [Koekemoer et al. (2007), sections 4–5](https://arxiv.org/pdf/astro-ph/0703095) describe the Gaussian resampling and correlated noise of the 0.03 arcsec products. Compare synthetic and observed aperture scatter, covariance and size at matched flux and weight. Validate stellar kernels on withheld stars. Benchmark ten image injections before scaling up.
