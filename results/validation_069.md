# Do the detector gains carry over to a second COSMOS tile?

**The result is inconclusive.** On tile 069, filtered Photutils matched both galaxies in 60 of 89 close catalog pairs. The original peak detector matched 55. The gain was 5.6 percentage points, with a 95% paired bootstrap interval from −4.4 to +15.8 points. The corresponding development gain on tile 066 was 21.9 points. These measurements concern source detection only.

| Method | Both galaxies | Selected galaxies matched | Detections matching selected galaxies | Detections without any catalog match |
|---|---:|---:|---:|---:|
| Peaks | 55/89 | 707/911 | 707/4,766 | 2,990 |
| Photutils | 62/89 | 733/911 | 733/6,236 | 4,104 |
| Photutils with aperture cut | 60/89 | 726/911 | 726/5,491 | 3,376 |

The two main methods agreed on 48 complete pairs. Filtered Photutils alone recovered 12 and peaks alone recovered seven. Neither completed the remaining 22. See [all 89 pairs](pairs_069.csv), where each detector column counts matched members from zero to two. Positions use zero-based tile pixels and sky coordinates in degrees. IDs refer to the archived query rows.

The filter removed 728 unmatched detections relative to unfiltered Photutils. Compared with peaks it added 386. A source missing from the reference catalog could still be real. The full list has 2,620 positions, of which 911 satisfy our galaxy criteria. The filtered method reached 79.7% selected recall and a 13.2% selected match fraction. All three methods missed the 80% requirement in both directions taken together. We did not run a new path search.

## Design and checks

- [Fixed settings](../configs/validation_069.json) and [code hashes](../configs/validation_code.json) preserve the 066 aperture threshold of 0.0788053 image units. The local aperture scatter was 0.03368, below 0.03940 on tile 066.
- The first 8,192 rows of ACS F814W tile 069 supply independent sky within the same survey. The catalog cones have a gap of 917.9 arcsec. The [30 registration checks](registration_069.csv) give a median offset of 0.137 pixel. Two exceed one pixel, and neither belongs to a tested pair. [View the overlay](../data/processed/validation069/registration.png).
- The 200 randomly sampled, separated 512 × 512 windows cover 13.085 usable square arcminutes. The science image and catalog mask required at least 98% coverage per window. Separate weight maps were not applied. Checking their impact is a priority before further calibration.
- We used one-to-one assignments within three pixels and selected pairs 0.2–1.6 arcsec apart. We resampled [windows](validation_069.csv) jointly across methods 4,000 times. Resampling 21 spatial blocks instead gave a 95% interval of −3.3 to +16.9 points. Neither interval accounts for variation across surveys. See [machine-readable estimates](validation_069.json).

## Reproduction

After installing both requirement files, run these checks offline from the repository root.

```sh
python -m src.pair_audit
python -m pytest -q tests/test_validation.py
```

For a fresh extraction use a separate checkout with curl and at least 3 GB free. Keep the original 066 summaries in place. The [download record](archive_069.json) identifies the 320 MiB compressed prefix and catalog query. IRSA can change query metadata on retrieval.

```sh
python -m src.validation_archive
python -m src.validate_field
python -m src.pair_audit
python -m pytest -q tests/test_validation.py
```

Keep 069 as a completed validation field. Use 066 development data for any revised selection rule. Check exposure coverage and match the photometric selection of detections and reference galaxies before opening another untouched region.
