# Calibration warning · tile 066

The predeclared consistency screen passed all eight broad tolerances. This does not establish exchangeability. With 999 resamples of 205 distinct calibration windows, the mean pair count was 242.48 versus 167.84 across 80 untouched windows. The corresponding medians were 72 and 65. A few crowded windows dominate the means.

The original science window at zero-based (11872, 9856), resampled four times, shows 184 local peaks versus 15 archive entries inside the detection border. The most crowded untouched window at (6976, 7136) shows 98 versus seven. Visual inspection finds many peaks on diffuse light around a single bright center in each. These are plausible oversegmentation failures. Counting distinct detection IDs cannot guarantee physically independent galaxies. Run python -m src.diagnostic to regenerate orange peak and cyan clean-catalog overlays.

Geometry exceeded the locked cutoff in 1/80 untouched windows and similarity in 6/80. Both exact 95% binomial intervals include 5%. The estimates differ and the sample is small. Treat all paired results as a detector stress test. Do not claim equal achieved false-alarm rates, astrophysical sensitivity or a discovery.

Keep the existing run frozen. For a new version, validate a spatially varying background and segmentation on development data, inspect extended-galaxy halos and require connected components with significant saddle contrast before splitting. Measure both misses and extra detections against a matched reference selection. Use new independent calibration and test fields for confirmation.
