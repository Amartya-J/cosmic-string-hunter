# Progress
- DONE 0 (3 passed).  environment, config and reproducibility. 1 CPU, 9.7 GiB RAM, 19 GiB free, Python 3.12.16. See requirements.txt.
- DONE 1 Ingest tile 066, verify 30 positions, export 8134 galaxies, mask, noise and inspection sets. See verification below.
- DONE 2 Verify perpendicular voting, weighted evidence and pixel provenance. See verification below.
- DONE 3 injections, timing, calibration, split lock, metrics.
- DONE 4 explorer, gallery.
- DONE 5 clean demo, methods and release.
- DONE 6 hardening and audit.
- 2026-12-21T06:45:48+00:00 Phase 1 verification, 11 passed in 3.44s. Ingest tile 066, verify 30 positions, export 8134 galaxies, mask, noise and inspection sets.
- Phase 2 troubleshooting. Initial ideal-line test 1 failed, 15 passed. Equal-support plateau chose 176 degrees instead of exact 0. Center-first vote order now resolves ties. 16 passed on repeat.
- Phase 2 development diagnostics. 100 fields, 406 of 544 clean catalog entries matched, 2 of 10 archive pairs at 0.4–0.8 arcsec had two matches. Eight had a single match, an ambiguous merge or missed detection. No archive pairs below 0.4 in this subset. BLOCKED general sensitivity claims. Keep provisional range and report resolved support only.
- 2026-12-21T06:47:59+00:00 Phase 2 verification, 18 passed in 3.25s. Verify perpendicular voting, weighted evidence and pixel provenance.
- Phase 3 catalog injection and removal passed. Image benchmark 10 of 10 complete. 0.201511 s/trial, estimated 151.13 s grid and 201.31 s controls, 16.15 GB free. Full run authorized by local budget. Resume with python -m src grid.
- 2026-12-21T06:52:15+00:00 Frozen split b939bfd127ee verified on mixed seed 9 replay. Five injection checks passed. Trial rows track coordinates, seed and provenance command. Calibration still running.
- Calibration complete. 999 simulations of 205 distinct windows. Eight loose agreement tests passed, three calibration verification tests passed. Validation 1/80 A vs 6/80 B. BLOCKED equal-achieved-rate conclusion. See results/diagnostic.md. Original windows show excessive peaks in extended light. No retuning. Held-out injections running.
- 2026-12-21T06:55:50+00:00 Additional development catalog test recovered six of seven injected pairs. Original path score 2, restored score 2. Six injection tests passed. Grid continues.
- 2026-12-21T06:57:26+00:00 Phase 3 verification, 34 passed in 6.12 s. 750 trials in 219.32 s, 1079 controls in 216.18 s. Conditional on ≥2 resolved pairs, A 2/567 vs B 342/567. Run b939bfd127ee. Next test local explorer.
- 2026-12-21T07:01:07+00:00 Phase 4, four viewer tests passed in 8.27 s. Streamlit AppTest ran simulated and observed fields with both rankings and zoom. Verified coordinate transforms at edges and 31 embedded PNGs. Browser screenshot check blocked by missing Chromium binary and CDN 403. Next run the portable demo in isolation.
- 2026-12-21T07:03:51+00:00 Phase 5 verification, 39 passed in 14.71 s. Clean src and configs only demo matched field.json byte-for-byte. Phase 6 applies to verified pilot software. The scientific conclusion remains blocked.
- 2026-12-21T07:03:57+00:00 DONE 6.1. Eight new property cases passed. Asymmetric PSF and nonfinite pixels also covered in previous tests.
- 2026-12-21T07:04:50+00:00 DONE 6.2. Median of five dev microbenchmarks. Tree 2.88× vs brute force, cached stamps 5.22× vs uncached, vectorized voting 2.38× vs frozen search. One equivalence test over 12 random cases passed. Keep frozen implementation.
- 2026-12-21T07:05:35+00:00 DONE 6.3. Development ablation guard passed. Baseline 19/30 localized, half width 18, removing faint penalty 16, excluding partial flags 19. No changes applied.
- 2026-12-21T07:06:13+00:00 DONE 6.4. Two triage tests passed. Wider windows and checklists for all validation flags. No independent exposures provided.
- 2026-12-21T07:07:19+00:00 DONE 6.5. Audit verified 1829 CSV rows against Parquet, recomputed both figures and metrics, checked 46 report values, seed and frozen code, and validated all three raw SHA-256 hashes. Prior work and provenance references checked separately.

## Final handoff · b939bfd127ee

- DONE 6.6. All 52 tests passed in 14.92 seconds with full data. The extracted portable layout passed 49 tests in 8.79 seconds and skipped three full-tile checks. Demo reproduced exactly in a fresh directory. See results/metrics.json, results/calibration.json and results/diagnostic.md.
- Result limited to a single-tile injection stress test. Recovery among 567 resolved cases was 2 for A and 342 for B. Distinct validation alarm rates and oversegmentation preclude claiming improvement at equal false-alarm rates. No discovery claim.
- BLOCKED public main update. Automatic approval review rejected the remote branch change. The supplied local Git history and source files include the work. Browser screenshot verification was unavailable. App logic and image integrity were tested.
- Next mentor review. Open results/Cosmic_String_Review.html, then compare calibration halos in results/triage.md with independent reductions. Establish a deblending benchmark including extended objects in new development windows. Require fresh calibration and independent held-out sky before comparing revised algorithms. Verify archive acknowledgment text before publication.

## Development follow-up
- DONE compare source segmentation on the original development windows. Keep the locked survey files intact.
- DONE compile paper source, verify figures and claims, distribute tool archives with checksums.
- 2026-12-21T21:36:46+00:00 DONE three-detector comparison and tool verification. Three tests passed. Downloaded verified source releases for SEP and Photutils and AASTeX 7.0.2. Sample class compiled after adding ulem and building local pdflatex format. Initial archive check expected old class name. Corrected validation to aastex702.cls. Next test a Photutils aperture filter.
- 2026-12-21T21:38:29+00:00 DONE filter check. Five development tests passed. Cut 2 frozen before checking 193 disjoint dev windows. Photutils after filtering matched 829/1007 selected objects and both members for 76/114 pairs. Peaks matched 764 and 51. The two lists still have different selections. No changes to the main survey.
- 2026-12-21T21:41:51+00:00 DONE working paper and guide. AASTeX 7.0.2 compiled to four pages, two scientific figures and one table. All 61 tests passed in 28.78 seconds. Header uses a project label pending human authorship review. No submission or remote push.
- 2026-12-21T21:42:31+00:00 Portable verification passed. Both figures regenerated from packaged data. 58 tests passed and three checks requiring the original archive skipped in 13.84 seconds. Mentor handoff starts in PAPER_GUIDE.md. Next scientific step is a new matched-selection calibration using independent sky. The main equal-rate claim remains blocked.

## Independent field validation
- DONE on ACS 069. The median offset was 0.137 pixel. The frozen filter matched 60/89 close pairs and peaks matched 55/89 across 200 windows. The window and block intervals both include zero. See [the comparison](results/validation_069.md) and page 4 of the paper.
- DONE verify 14 small IRSA downloads and index 81 tiles and 577 pointings. The manifest, fetcher and indexes are in datasets/. Large raw images and caches remain external.
- DONE 65 tests passed in the archive workspace. A clean checkout passed 56 with nine skips for optional upstream archives, raw data or review frames. Its pair table reproduced byte for byte. The offline pilot audit covered 1,829 rows and 46 reported values.
- NEXT compare image coverage against ACS weight maps and align photometric selection using development sky. Preserve 069 as a completed check. Do not recalibrate path rankings until the selection and alarm-rate requirements are addressed.

## Weight map and photometric selection
- Verified the original download of the paired 066 weight map. The science-to-weight coordinate discrepancy was below 0.000001 pixel at 25 points. After a workspace restart, restored the published Git tree and repeated the download against both original checksums. No changes to the calibration, final test fields or 069 experiment.
- Both weight map checksums matched. The cache uses 6.4 GiB. Five unit tests passed for map alignment, invalid weights, noise rejection, partition enforcement and pair identities.
- All 27 initial rules failed on fit data. Preserved selection_strict.csv, with no results calculated on the 193 check windows at this stage. The test suite passed 68 checks with two external-data skips.
- DONE 11 of 90 extended rules qualified in fitting. The frozen choice retained 72/76 baseline pairs and left 2,942 unmatched detections. The original agreement goal remains unmet. See [the study](results/selection_066.md). The suite passed 71 checks with two skips for optional upstream archives and the separate 069 strip.
- NEXT compare neighbor-masked background estimates on the original 100 fitting windows. Account for shared galaxies when interpreting pair losses.

## Neighbor masking and catalog coverage
- DONE verify 12 new supporting tables from six catalogs across two additional disjoint cones. All 26 files passed the offline audit. The 5,996 additional rows include multiple measurements of the same sky.
- DONE cross-match 544 fitting galaxies. 395 fall inside the search footprint. Of 45 covered pairs, 11 have unique COSMOS2020 positions on both sides.
- DONE replay 100 fitting windows. Neighbor masking recovered 37/58 pairs versus 35/58 with the simple ring, adding 86 unmatched detections. See results/neighbor_sky.md. The suite passed 75 tests in 15.55 seconds, with two external-input skips.
- NEXT test background bias against known injected fluxes on development sky. Time ten injections before expanding. Keep the 193-window check and tile 069 frozen.

## Internal research council
- DONE Four independent AI reviews of c192106. Added reproducible selection, search, statistics and noise provenance audits. These are internal checks, not external peer review.
- DONE 14 new COSMOS2020 queries cover 149 previously unscreened positions. An offline refetch check confirmed every table checksum and schema. There are 426 unique positional associations among 544 galaxies, yet only 11/58 fully matched pairs.
- DONE 10 simulated timing injections averaged 0.0683 s, estimating 34.17 s for 500 trials. With 12.95 GB free the 500 controlled images then took 35.15 s. Neighbor masking helped at eleven pixels and hurt at eight. The original detector remains unchanged. See results/flux_summary.json.
- DONE 19 targeted checks passed before the additional live row reversal audit.
- DONE Reversal on 100 development windows, full empirical curves with 10,000 paired window draws, and 12 catalog-offset controls. Added the Method B equation and reconciled two supplied critiques with the audit. Initial geometry assertion rounded the radial upper bound down to 225. Corrected to a conservative edge clearance above 29 pixels, then verified 99 tests passed with two skips.
- DONE Ten wide-path timing trials projected 66.15 s. The 100 new 3.2 arcsec images took 91.43 s. Reversing edge order changed 30 B localization outcomes with scores unchanged. See docs/council_review.md. No pilot file or threshold changed.
- DONE 100 tests passed in 21.20 s with two skips for optional upstream software archives and the full 069 strip. A clean Git export passed 93 checks in 8.37 s with nine skips for external inputs and portable frames. Whitespace checks passed.
- NEXT Isolate the weighting terms with the detector, graph and tie rules fixed on development data. Predeclare the alarm-equivalence margin and geographic split before independent validation. Keep the saved ROC analysis descriptive.

## Component study and independent strip
- DONE 2026-12-22. Locked the nine objectives, disjoint bands, pilot grid, ±2 percentage point alarm tolerance and held-out evaluation rule in configs/components.json. Verified programming against the original candidate solver. Ten development timing pairs took 23.74 s for a projected 213.68 s on 90 injected images with 90 paired observed backgrounds. Full development study in progress.
- DONE 2026-12-22. Obtained 12,288 science rows and matching weights on 089 plus an ACS catalog query. Verified the coordinates at 25 points and 30 isolated objects. Median offset 0.098 px. Reserved 154 distinct calibration, 180 observed validation and 150 injection windows. Timing on ten independent seeds on calibration images projected 507.12 s for all 484 windows with 8.73 GB free.
- DONE 2026-12-22. Five component and design tests passed in 3.73 s. Simulated 50,000 paired control experiments per size and discordance scenario. This strip alone cannot clear the predeclared conservative equivalence criterion. Keep diagnostics separate from any survey result.
- DONE The 089 control scan took 309.86 s including input checks. All eight mean checks passed. The independent alarm check found six versus three alerts on 180 windows. The exact similarity interval excludes 5% and the paired interval extends beyond both tolerance bounds. No equality claim. The subsequent 150-trial exploratory scan took 94.03 s. It localized 57 versus 79 and recovered 1 versus 77. Five targeted offline checks passed before the final cross-replay tests.
- DONE Reviewed all eight distinct alarm windows with scores held fixed. Reconstructed every winning pair. In window 168 all 20 similarity support detections follow the same narrow streak. Preserve the window as an unclassified negative-control stress case. Added calibration resampling and a spatial concentration diagnostic. Do not train on this control strip.
- DONE Development scan finished in 615.29 s. A crowded field made the ten-trial projection optimistic. An alternative exact bound reproduced the table byte for byte in a separate 172.36 s run on the same hardware under varying load. Full similarity localized 50/90, correlation only 39 and geometry 23. No component was removed.
- DONE Three independent internal reviews reconstructed the trial and control results, confirmed the registered field separation, and highlighted threshold feasibility, spatial dependence, tied maxima and changed lines. The final suite passed 113 checks in 20.33 s. Two skips require optional upstream archives and the 069 strip. A clean export passed 106 in 9.79 s with nine external-input skips.
- NEXT Develop a crowding-adjusted geometry baseline and streak and halo negative controls on development data only. Preserve all 089 counts. See docs/transfer089.md for sample planning and unresolved limitations.

## How the Hubble test works
- DONE 2026-12-22. Recorded 10 development timing groups in 14.67 s, projecting 132.03 s for 90 triplets. Verified all 270 measurements after the environment restarted. The complete elapsed-time log was unavailable after restart.
- DONE Geometry adjusted for pair count recovered 3/90 versus 0/90 for raw geometry with four alarms each on unmodified sky. The span gate kept 49 similarity recoveries while trail-image alarms fell from 90 to four. All results are exploratory. Published the reproducible tile 066 example. The full suite passed 118 checks in 21.17 s. Two checks still require optional upstream archives and the full 069 strip.
- NEXT Test sparse and short paths, curved trails and halo fragmentation before a fresh-sky comparison. Preserve 089 as an earlier diagnostic.

- 2026-12-22 23:44 CST. DONE registration of 099, median 0.153 px for 30 matches. Locked 180 of 228 eligible patches. Ten 066 benchmark images averaged 0.431 s, projecting 258 s for 600 evaluations. 6.57 GB free. IN_PROGRESS control gate and paired trials. Resume with python -m src.span_stress run.
- 2026-12-22 23:50 CST. DONE 099. Eight control mean checks passed. The 600 evaluations took 268.3 s summed over saved windows, compared with 258.3 s projected. Of 55 correct short recoveries, 48 failed span and all seven survivors relied on extra pairs. Three of 120 original controls survived. Reviewed all five alerts. Reconstructed all seven short survivors. Suite 124 passed and 2 skipped for optional archives and the full 069 strip. See docs/span099.md. TODO develop a diagnostic on 066 for domination by one light region and test real mergers. Keep 099 closed for future tuning.
- 2026-12-22 23:54 CST. IN_PROGRESS light-region experiment. Galaxy Zoo Hubble catalog verified by hash, 656 entries inside the development strip. Ten short simulations averaged 0.130 s. Projected 241.1 s including a factor of five for crowded patches. Free space 6.53 GB. Resume with python -m src.regions066 run.
- 2026-12-23 06:02 UTC. DONE 372 development evaluations in 51.59 s after setup. The connected-light warning kept 81 of 83 short recoveries. Added 656 Galaxy Zoo entries, 12 matched examples and 1,130 isolated associations with usable COSMOS2020 photometric estimates. Recomputed counts for 29,300 placements on 293 windows across eight width models. Updated the nine-page manuscript and checked figure and table integrity. Recovered the 069 prefix from 20 verified chunks, rebuilt the strip with the original digest and verified official upstream archives. Full suite 132 passed in 20.48 s with no skips. TODO extend tracks across adjacent development windows with deduplication and mask accounting, then test the frozen warning on unused sky. See docs/regions_and_population.md.

- 2026-12-23 00:21 CST. IN_PROGRESS connected triplets on development tile 066. Found 65 nonoverlapping triplets above 98% coverage per panel. Ten image injections averaged 0.310 s for a projection of 100.9 s across 325 scenes. Disk free above 5 GB. Resume with python -m src.linked066 run.
