# Longer lines on Hubble COSMOS tile 066

**Development experiment, 23 December 2026.** The [paper](../paper/Cosmic_String_Pilot.pdf) reports the catalog analysis on page 8 and the image experiment on pages 9–10. No candidate is confirmed. All experiments here reuse development sky. The independent transfer records remain unchanged.

## How many selected centers can a long line cross?

We extended the same 29,300 placements from the [short-strip study](regions_and_population.md). All 1,172 earlier field-by-model summaries were reproduced before the length comparison. Of 15,429 lines whose longest rectangle fit in the development band, 8,592 across 251 windows passed the mask requirement. Every length uses those same placements. The mask is sampled every pixel on three longitudinal traces. Thin gaps can escape that check.

| Model | 10.08 arcsec | 32.64 arcsec | 60 arcsec | 120 arcsec |
|---|---:|---:|---:|---:|
| Fixed 0.8 arcsec | 232 | 1,395 | 3,079 | 6,031 |
| Fixed 0.5184 arcsec | 96 | 688 | 1,727 | 4,111 |
| LePhare | 7 | 66 | 188 | 621 |
| EAZY | 6 | 55 | 170 | 559 |

Each entry counts placements crossing at least two centers. The [source file](../results/length_sources066.csv) contains 2,863 distinct selected ACS centers and 1,821 usable isolated associations with COSMOS2020 CLASSIC. The photometric models also reduce the sample and preferentially exclude crowded systems. They use the illustrative tension, inclination and lens redshift from the earlier experiment. [Window counts](../results/length066.csv) and [summaries](../results/length066.json) are catalog diagnostics. Lines share galaxies and sky. Survey sensitivity cannot be inferred.

## What the detector actually recovered

The 65 contiguous rectangles each consist of three 512-pixel patches. The same rectangle supplies five scenes. A single detection pass avoids duplicate identifiers and internal edge margins. These are adjacent portions of one mosaic. We have not tested stitching separate pointings with different distortion solutions.

For each line the new ranking takes the strongest admissible pair at either end and uses the weaker weight. The middle third cannot drive this score. Pair midpoints determine membership and the outer panels are separated by more than the maximum allowed pair distance. The comparator maximizes the sum of disjoint weights over the entire image. Both search the full angular grid.

| Scene | Summed weights | Weaker end |
|---|---:|---:|
| Three bright aligned doubles, recovered | 16/65 | 59/65 |
| Two bright outer doubles, recovered | 4/65 | 59/65 |
| Unmodified sky, alerts | 4/65 | 4/65 |
| Last double rotated by 30 degrees, alerts | 9/65 | 14/65 |

Recovery needs a threshold pass, both outer true pairs, an angle error at most six degrees and distances to the fitted line no greater than 0.6 arcsec at both true endpoints. In the three-source case the rankings localized 58 and 60 trials respectively before thresholding. Their gap was mainly at the threshold. Simulations are deliberately bright and favor the outer-thirds design. A separate seam test resolved 129 of 130 planted boundary doubles in joined images versus zero under independent clipping. The prior 12-pixel perimeter exclusion explains the failure for that particular layout.

The [independent voting replay](../results/link_audit066.csv) reproduced all 260 weaker-end scores and fitted lines in the four primary conditions. It shares the source finder and similarity function. Among the 14 rotated alerts, 12 used the planted lower double and another, unrelated upper pair. Two missed both. A single convincing pair can collect false support at the other end.

## Did the original alerts continue?

Only one original alert was shared by both methods. Equal counts in this small sample cannot establish equal rates. The [block sensitivity calculation](../results/link_sensitivity066.json) resampled 39 groups across five folds with recalibration in each of 4,000 draws. For original alerts the central 95% range of weaker-end minus sum differences was −5.3 to +9.1 percentage points.

We extrapolated the 60 nonempty weaker-end fits in both directions without changing their angle or position. The follow-up sampled a 512-pixel patch after a 32-pixel gap, keeping the same pair voting rules and the original triplet cutoff. Of 120 directions, 14 fell outside the development band and 25 failed coverage. Three of 81 tested directions had support, compared with 26 of 486 displaced lines. The six controls within each patch shift the prediction by ±1.2, ±2.4 and ±3.6 arcsec.

Among alerts 11, 27, 28 and 57, zero of seven testable directions had a further pair above threshold. One direction was outside the band. One of 42 shifted controls passed. Neighboring fields can overlap other development data. The test is exploratory and the probability of encountering further sources is unknown.

- [Frozen plan](../configs/links066.json) and [timing gate](../results/link_timing.json)
- [Fields](../results/link_fields066.csv), [scores](../results/links066.csv), [calls](../results/link_calls066.csv) and [summary](../results/links066.json)
- [Sky endpoints](../results/link_sky066.csv) are clipped line fits on the original sky, not galaxy coordinates or discoveries.
- [Neighboring-patch tests](../results/link_extensions066.csv) retain missing directions separately from failed predictions.

## Reproduction

Prepare the original 066 inputs and the CLASSIC catalog first. Run the following in a fresh working copy. The benchmark locks the input hashes for each checkpoint. Resume via the run command without repeating that benchmark. The full search took 416.49 seconds including contention, exceeding the 100.87-second estimate because fields 23 and 58 together accounted for approximately 261 seconds. Both fields remain in the results.

```sh
python -m src.length066
python -m src.linked066 benchmark
python -m src.linked066 run
python -m src.link_report
python -m src.link_audit
python -m src.link_sensitivity
python -m src.link_followup
python paper/linked_figure.py
python paper/build.py
```

For an offline audit run `python -m pytest -q tests/test_linked066.py tests/test_manuscript.py`. The optional upstream archive test requires the pinned releases. A future independent test should vary orientation, place sources according to the catalog rather than forcing both ends, include empty extensions and reserve fresh sky for the full scan. A missing continuation may simply mean there is no usable background galaxy.
