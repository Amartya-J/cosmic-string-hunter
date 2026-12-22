# Can neighboring galaxies bias the local sky estimate?

**Two extra pairs came at the cost of 86 more unmatched detections.** This check used only the 100 fitting windows on ACS tile 066. The four losses reported on the other 193 windows motivated this test. Those windows were left untouched here.

| Method | Matched galaxies / 544 | Both members / 58 | Detections | No full catalog match |
|---|---:|---:|---:|---:|
| Original filtered Photutils | 446 | 38 | 2,976 | 1,970 |
| Extra cut with original ring | 439 | 35 | 2,587 | 1,597 |
| Extra cut with neighbor masking | 441 | 37 | 2,677 | 1,683 |

The original detector uses a 7 × 7 aperture. The second and third rows add a circular measurement with radius six pixels. We changed only its background estimate. We excluded pixels within six pixels of any other original detection from the 10–12 pixel sky ring. Of 1,102 affected positions, nine retained the original estimate because fewer than 60 valid sky pixels remained. The fixed flux threshold and noise calibration isolate this change. Masking can itself change sky noise, so a new search would require recalibration.

Compared with the original ring, 96 detections entered and six left. The two additional complete pairs lie in fields 20 and 28 with separations of 1.262 and 0.500 arcsec. No complete pair was lost in this comparison. Just six pairs are narrower than 0.6 arcsec. We cannot establish a separation trend. Unmatched detections are not automatically false alarms.

The new rule matched 441/544 selected galaxies, but only 441/2,677 detections matched that list. We kept the prior detector. No new path search was run. Next, measure background bias with known source fluxes on development data and use independent sky for confirmation.

## Files and replay

[Window counts](neighbor_windows.csv) · [Pair identities](neighbor_pairs.csv) · [Affected positions](neighbor_affected.csv) · [Summary](neighbor_sky.json)

With the [066 inputs](selection_066.md) in place, run `python -m src.neighbor_sky`. Use `python -m pytest -q tests/test_neighbor_sky.py` for offline checks. The [catalog coverage screen](../datasets/README.md) is independent of these measurements.
