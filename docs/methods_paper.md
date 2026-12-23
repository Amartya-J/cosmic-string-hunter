> This file documents the original pilot. The [current manuscript](../paper/manuscript.tex) adds independent fields and [new catalog and light-region tests](regions_and_population.md).

# A paired recovery experiment on COSMOS ACS 066

**Pilot methods draft · b939bfd127ee · 21 December 2026**

## Question and prior work

Does adding image similarity improve recovery of simulated straight cosmic strings at fixed field-level false-alarm rate? Christiansen et al. previously searched 1.64 square degrees of COSMOS and reported no evidence for strings. This exercise examines method sensitivity. It neither establishes discovery priority nor constrains string tension.

## Data and registration

We downloaded the [ACS v2.0 F814W science tile](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/) and the [September 2007 ACS photometry catalog](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html) through Gator. The config records download dates, SHA-256 hashes and a 441 arcsec cone enclosing the footprint plus at least 6 arcsec. We used zero-based pixel centers, removed duplicate sky positions within 0.09 arcsec and used query row IDs tied to the exact catalog. We checked 30 compact isolated objects over 30 cells. The median radial error was 0.099 px and the maximum 0.727 px. The median x and y offsets were −0.021 and +0.006 px. The one-pixel stop rule passed.

Starting from 33,863 cone rows, 20,908 lay inside the buffered tile. Sequential mask, flag, galaxy, brightness, size and uncertainty cuts left 19,993, 19,283, 18,743, 8,419, 8,301 and 8,134. The mask covers blank borders, nonfinite pixels, bright sources, flagged damage and approximate diffraction spikes. It leaves 99.8642 arcmin² using the nominal plate scale. For 499 nearby blank 7 × 7 apertures, the robust sum scatter was 2.13 times the independent-pixel estimate. The local noise normalization is an empirical weight, not a likelihood. Bright diffuse halos can survive this mask.

## Search model

For an ideal static straight string, the split in radians is approximately 8π(Gμ/c²)(D_ls/D_s)sin(i). A tension of 10⁻⁷, ratio 0.5 and inclination 90° give 0.2592 arcsec or 8.64 px. This example fixes distances, which are unknown for any proposed path.

We use a local tangent plane for catalog coordinates and a 0.03 arcsec pixel scale within rectified windows. A spatial tree enumerates separations from 0.2 to 5 arcsec. The line normal follows the pair direction. Each midpoint votes in the nearest 2° normal bin and three bins on either side. Offset cells are 0.12 arcsec apart, within 0.09 arcsec plus half the pair separation. A greedy disjoint selection prevents repeated use of one detection within a line. A counts pairs in traversal order. B prioritizes larger weights on the same grid. Ties keep the first maximum. Removing the strongest support recomputes disjoint support for that fixed line. This is a greedy approximation.

B resamples by translation only. We subtract an outer median, mask neighboring centers and use common pixels. Flux and second moments use positive signal above one local robust sigma. The weight is positive correlation times the square root of the smaller-to-larger flux ratio, times exp(−|Δsize|/3 − |Δangle|/4), divided by 1 + max(0, residual RMS in noise units − 1)/4. Sizes are in pixels, angles in radians. Faint or compact pairs receive a factor 0.25. Separate partial flags record flux imbalance or high residuals. No weight is a discovery probability.

## Blinding, simulation and controls

Development, calibration and test windows occupy separate tile bands. Windows are 512 px square, at least 98% usable and separated by at least 32 px. WCS, masks and local stellar PSF estimates are instrument checks. No test recovery results entered threshold selection. A catalog check recovered six of seven injected supports and restored the original score after removal. It tests geometry alone.

Each image trial maps the source-plane brightness of six randomized elliptical Gaussian galaxies onto opposite sides of one line by shifting each image-plane coordinate toward the string by half the split. A grazing source permits partial duplication. We convolve the mapped intensity with the local median kernel of five compact stars, draw independent pixel Poisson deviates and add them to the measured ACS background. The assumed conversion is 40 quanta per local noise sigma. These are simplified sources, not calibrated ACS magnitudes. The forced six-source density is deliberately artificial. A mixed-splitting timing example is separate from the fixed-splitting grid.

The same 1.3 px Gaussian smoothing, 4.5 robust sigma peak threshold, 7 px local maximum suppression and centroid refinement apply to controls and injections. This basic deblender reproduced only 406 of 544 cleaned catalog positions within 3 px in 100 development windows. There were 2,769 local peaks, including sources outside the reference selection. In the 0.4–0.8 arcsec bin, eight of ten reference pairs had only one match. The data cannot separate merging from missed detection. We restrict interpretation to paths with at least two resolved pairs.

We timed ten injections at 0.202 s per trial, then ran 50 trials at each of five splittings and three brightness levels. The two searches saw identical images. Recovery requires the highest-scoring line to pass the empirical threshold, lie within 6° and 0.6 arcsec of truth and support at least two distinct injected pairs with both positions matched within 3 px. The lock predates held-out analysis. Uncertainty uses 2,000 paired resamples by distinct window for pooled rates and differences, plus 95% Wilson intervals per cell. Windows from one tile cannot represent independent surveys.

We computed maxima for 999 whole-window bootstrap controls with 5% extra pixel RMS, preserving masks and clustering within 205 distinct windows. The empirical tail equals (1 + number of maxima at least as large)/(1 + number of controls). The nominal per-field target was 5%. We screened density, pair bins and maxima against 80 separate untouched windows. The broad consistency checks passed despite a 242.48 versus 167.84 mean pair count. A few extended sources dominate. See [diagnostics](../results/diagnostic.md).

## Measurements and limitations

| Measure | A | B |
|---|---:|---:|
| Strict score cutoff | >18 | >1.44386 |
| Untouched alarms | 1/80 | 6/80 |
| Alarms per arcmin² | 0.191 | 1.148 |
| Raw simulation count | 2/750 | 342/750 |
| Resolved cases | 2/567 | 342/567 |

The 279 distinct test windows cover 18.2406 arcmin². Two paths were recovered by both methods, 340 by B alone and zero by A alone. Among resolved cases, B minus A was +59.96 percentage points (95% window bootstrap +56.18 to +63.54). The interval describes sampling within this simplified run. It excludes uncertainty in calibration and selection. The faintest group produced no recoveries.

![Recovery by angular splitting](../results/recovery.svg)

The achieved rates differ. The exact binomial 95% alarm intervals were 0.03–6.77% and 2.80–15.61%. Geometry required 19 supports, so six injected doubles could pass only with additional alignments. Oversegmentation, a nonrepresentative source model and the discrepancy in control tails prevent an equal-rate conclusion. No inference is warranted for unresolved sources, real strings or sky abundance.

![Control score distributions](../results/null.svg)

## Review and freeze protocol

Check split galaxies, physical pairs, ordinary lenses, stellar halos, diffraction spikes and detector artifacts. Inspect wider surroundings and repeat on independent exposures or bands. Preserve the code, checksums, selection, masks, scores and review log before follow-up. Predict continuation on unseen images and compare colors or spectra. Seek independent astronomical review. Do not retune this test set.

## References and acknowledgments to complete before publication

[Christiansen et al., GOODS](https://arxiv.org/abs/0803.0027) and [COSMOS](https://arxiv.org/abs/1008.0426). NASA/ESA Hubble, COSMOS collaboration, NASA/IPAC IRSA. [Insert required archive wording, observing program IDs and catalog citations after verification.] [Add independent reviewer and data availability statement.]
