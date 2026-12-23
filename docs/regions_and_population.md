# When several pairs come from one bright patch

The revised [paper](../paper/Cosmic_String_Pilot.pdf) separates the detector test from the question of how much signal the sky could supply. These calculations use the development band of tile 066. The transfer records from 089 and 099 stay frozen.

## Holding the candidate line fixed

The previous span rule penalized short paths by design. We tested a different question on the same 90 development backgrounds. Does one connected area of light touch at least two of the winning pairs and account for at least half of their combined score? Each pair contributes only once to a given region, even if both endpoints fall in it. Regions can share an edge, so their fractions need not sum to one. The code takes the largest qualifying fraction. The flag has no effect on fitting or calibration.

| Scene on each of 90 backgrounds | Passed original criteria | Also passed span | Also passed connected light |
|---|---:|---:|---:|
| Three simulated doubles across 1.2 arcsec | 83 | 14 | 81 |
| Six simulated sources, original grid | 49 | 49 | 49 |
| Unmodified background | 6 | 3 | 0 |
| Artificial streak | 90 | 4 | 0 |

The last two columns apply independent checks to the first column. Both simulated path rows require the correct angle, offset and at least two matched true pairs. The others count alerts. The connected-light check retained all 14 short recoveries passing span and 67 more. It lost two of 83. A linked area may join separate objects, including two true images. The rule is a review aid with no validated false-alarm rate.

- [Scene records](../results/regions066.csv) include each score, the out-of-fold cutoff, share and both decisions. Fold numbers refer to 4096-pixel horizontal bands. Only original backgrounds outside the current fold set the score cutoff.
- [Galaxy Zoo subset](../results/zoo066.csv) records the 656 entries in the development band. The warning occurred in five of six merger-vote windows and zero of six smooth comparisons. All twelve scored below the alert threshold. Figure 5 shows every selected crop. These are small, deliberately chosen examples. They may overlap the first experiment and cannot extend its denominator.
- [Input catalog](https://data.galaxyzoo.org/) is Galaxy Zoo Hubble Table 4, described by [Willett et al. (2017)](https://doi.org/10.1093/mnras/stw2568). The fractions come from different decision-tree branches. Requiring at least ten responses to the odd-feature question avoids treating a one-vote classification as unanimous evidence for a merger. We thank the Galaxy Zoo volunteers.

## Counting opportunities before rendering a signal

In [Christiansen et al. (2011), Section III](https://arxiv.org/pdf/1008.0426), catalog density and source redshifts enter the expected number of lensed pairs. Our check asks how many selected galaxy centers fall inside each of 29,300 finite strips on actual development sky. There are only 293 unique windows. We keep zero counts and reuse the same 100 angles and offsets per window across models.

- [Fixed-width counts](../results/strip_counts066.csv) show 597 placements crossing at least two centers at 0.8 arcsec, drawn from 96 windows. Even at 3.2 arcsec, just 20 placements contain six or more. The nominal length is 10.08 arcsec. The original injections jitter their source positions around that length.
- [CLASSIC associations](../results/photoz066.csv) use [COSMOS2020](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos2020c_colDescriptions.html), [Weaver et al. (2022)](https://doi.org/10.3847/1538-4365/ac3078). Of 1,728 ACS centers, 1,278 passed the reciprocal isolation test and 1,130 also had usable galaxy estimates from both codes. Isolation dilutes the crowded cases of most interest. A missing redshift is unknown, not evidence that a source lies in front of the lens.
- [Distance-dependent counts](../results/photoz_counts066.csv) use an illustrative perpendicular string at redshift 0.5 and dimensionless tension 0.0000001. The LePhare and EAZY calculations yield 10 and 9 placements crossing two centers respectively, involving seven windows each. Under the deliberately generous unit distance ratio for every selected center, 266 placements qualify. That comparison changes both coverage and distances. It bounds only the selected center count in these rectangles under the stated geometry. No number in this calculation measures lensing probability, survey efficiency or a tension limit.

## Next work, in order

1. Test longer continuous lines on development mosaics. Carry one sky-coordinate line across adjacent windows, propagate masks and prevent repeated counting in overlaps. Reproduce the measured short-strip counts as a limiting case. Compare the number of distinct parent sources available before attempting a large image grid.
2. Incorporate unresolved sources and representative extended morphologies. Sample redshift distributions for each galaxy, retain foreground and missing-source scenarios and measure the failure rate on partially duplicated light. The [COSMOS2020 release notes, section 4.7](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/COSMOS2020_DR4_1_1.pdf) document different redshift probability formats. A disagreement between two point estimates is insufficient for this step.
3. Lock the warning before testing on unused sky. Include curved artifacts, observed bright halos, conventional lenses and blended true doubles. Report losses by separation and surface brightness. Compare independent tiles and account for threshold uncertainty. The earlier [alarm-rate study](transfer089.md) gives the scale of the required sample.
4. Calibrate the maximum obtained after the full line scan. Review any surviving alignment in individual exposures and adjoining images, then compare matched colors of full doubles. [Morganson et al. (2010), Section 7](https://arxiv.org/pdf/0908.0602) describe both adjacent-field checks and the danger of rejecting partial images by color alone. Single-filter similarity cannot confirm a string.

## Reproduction

From a checkout with the original 066 science image, reference, mask and selected catalog prepared, run the following. The two new catalogs download on demand with checksums. The benchmark must precede the full run. Preserve the published run files when comparing machine-dependent timing.

```sh
python -m src.regions066 benchmark
python -m src.regions066 run
python -m src.strip_counts066
python -m src.photoz066
python paper/region_figure.py
python paper/morphology_figure.py
python tools/fetch_releases.py
python paper/build.py
```

The published figures are included. A clean clone can audit the scientific tables without the raw images using `python -m pytest -q tests/test_regions_population.py tests/test_manuscript.py`. The upstream package integrity check needs the optional releases. See [the paper](../paper/manuscript.tex) for acknowledgments and [input settings](../configs/photoz066.json) for the exact IRSA query.
