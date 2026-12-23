# A minimum span loses short simulated paths

The 1.5 arcsecond check removed 58 of 60 straight streak alerts and 56 of 60 curved streak alerts. It also removed 48 of 55 correctly recovered short paths. **Keep span as a warning for human review.** The detector remains unchanged.

## Sky and protocol

We used the first 6,144 rows of the [COSMOS ACS F814W tile 099 science and weight images](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/), 20,480 columns each. The [manifest](../results/strip099.json) records the URLs, range hashes, reconstructed planes and catalog. See [data credits](../datasets/README.md). The smallest gap between catalog cones was 460 arcsec relative to earlier tiles. Among 30 isolated objects the median centroid offset was 0.153 pixel, the maximum 3.14 pixels. The median systematic vector had length 0.048 pixel. The image and weight coordinates agreed to within 0.01 pixel.

Of 228 eligible 512 × 512 patches with at least 98% coverage, we assigned 120 to the untouched control and 60 to injection tests. We kept 2 × 2 grid blocks together, with 64 pixels or more between patches. The [assignment](../results/fields099.json), [models](../src/span_models.py) and [analysis plan](../configs/span_stress.json) were committed locally before scoring. All eight mean comparisons passed the existing screen against the development sample. The screen is loose. For example, pair counts averaged 227 versus 185 and the allowed difference was 172. This does not establish matching extreme tails.

We used all 90 original development windows on tile 066 for one fixed similarity threshold. This differs from the earlier cross-validation by fold on 066. No 099 score entered calibration. An alert requires a score strictly above 1.880608 rounded here, the fourth highest development maximum. We then measured the weighted 10th to 90th percentile range of pair midpoints projected along the winning line. A span of at least 1.5 arcseconds passes. No second search or threshold adjustment followed a rejection.

For simulated paths, recovery also requires an angle within 6 degrees, signed offset within 0.6 arcseconds and two disjoint true pairs with both endpoints matched within three pixels. The simulations use bright Gaussian sources at level 900 with fixed splitting of 0.8 arcseconds. All four layouts share the orientation and outer source parameters for each patch. Positions change with extent, and photon noise is independent. Blurring uses stars from 066 as a surrogate. Straight and bent intensity ridges share the same orientation, amplitude, width and modulation. A separate arm adds a smooth circular halo with shot noise.

## Results

The three columns count fields. Only the last two require a correct location. Each row uses the same 60 injection backgrounds.

| Simulated path | Above cutoff | Recovered | Retained after span |
|---|---:|---:|---:|
| Three doubles across 1.2 arcsec | 59 | 55 | 7 |
| Three across 2.4 arcsec | 57 | 51 | 51 |
| Three across 9 arcsec | 58 | 56 | 56 |
| Two across 9 arcsec | 8 | 6 | 6 |

The seven short survivors each included all three true pairs plus 1–13 additional pairs. In a [follow-up reconstruction](../results/span_short099.csv), holding the fitted line fixed and using only the matched pairs gave spans of 1.18–1.20 arcseconds. All seven needed unrelated matches to pass. This diagnostic requires simulation truth and cannot be applied directly to real sky.

Sparse paths failed earlier. The top line was correctly located in 53 of 60 images before the score requirement. Only six correct paths cleared the cutoff. Relaxing the span check alone would recover none of those losses.

| Image type | Patches | Alerts | Retained after span |
|---|---:|---:|---:|
| Untouched controls | 120 | 5 | 3 |
| Original injection backgrounds | 60 | 0 | 0 |
| Straight ridge added | 60 | 60 | 2 |
| Curved ridge added | 60 | 60 | 4 |
| Smooth halo added | 60 | 1 | 1 |

The 600 evaluations represent 180 distinct patches from one strip. Halo alerts were too rare to judge rejection. These are descriptive stress tests with no equal-rate comparison, survey completeness estimate or discovery claim.

## Follow-up review of all five control alerts

We independently rebuilt membership in each winning bin and checked its matching score. To flag repeated peaks, we linked neighboring pixels above the detection threshold using eight-way connectivity and assigned each centroid to its nearest such pixel within two pixels. This exploratory check changed no decisions. Connected light can merge separate objects or fragment one galaxy.

- Fields 20 and 107 show narrow streaks and both failed span.
- Field 54 passed. Its strongest connected region contains 35 of 98 selected endpoints. A bright extended source is a plausible explanation.
- Field 81 passed. Four of seven pairs have both endpoints in the same connected region.
- Field 92 passed. Most selected pairs cluster near the right edge, with one much farther left. No pairs have both endpoints in one region.

The [alert audit](../results/span_review099.csv) lists window centers, not object coordinates. Next, test whether the score is dominated by one bright region across a broader set of negative controls including real mergers. Develop on 066. Reserve different sky for any new validation.

## Reproduction

The [600 rows](../results/span099.csv), [summary](../results/span099.json) and both audit CSVs support offline checks with `python -m pytest -q tests/test_span099.py`. For pixel reproduction, prepare the original 066 development inputs first. In a fresh working copy run the following.

```sh
python -m src.strip099
python -m src.prepare099
python -m src.span_stress benchmark
python -m src.span_stress run
python -m src.span_review
```

The benchmark writes machine-specific timing and locks the run to it. Resume interruptions with the run command alone. Keep the published timing file and results together when comparing runs. Input changes invalidate checkpoints. The new strip is about 2 GB including compressed chunks, with a further 126 MB mask. No raw sky files are committed.
