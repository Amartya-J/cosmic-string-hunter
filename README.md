# Cosmic String Hunter

[Read the 17-page paper](paper/Cosmic_String_Pilot.pdf) · [Editable source](paper/manuscript.tex) · [New experiments and data](docs/linked_search.md)

[Independent validation plan and feasibility results](docs/independent_validation.md) · [Ten development cases](results/pilot_lines066.csv)

**30 December 2026.** On 21 previously unscored Hubble galaxy stamps, projection localized 13 bright compact doubles versus six for ordinary matching. Neither search raised an alert at its independently calibrated cutoff. [Blind search and matched single-source controls](docs/blind_double.md) · [Illustrated results](paper/figures/blind_double_appendix.pdf)

**External Hubble test.** Four components reduced held-out error on 27/27 new galaxies, but centrally placed compact doubles retained only 12.5% of their injected template amplitude at the median, versus 87.1% off center (21 galaxies). A buffered test improved 22/27. [Illustrated results](paper/figures/external_transfer_appendix.pdf) · [Methods, measurements and prior work](docs/external_transfer.md)

**Galaxy-light model.** Four components reduced held-out subtraction RMS for galaxy 12353 by 86.6% on the original split and 88.1% on the swapped split. Both peak errors remain above the acceptance cutoff. [See the observed image and residuals](paper/figures/galaxy_light_appendix.pdf) · [Measurements](results/galaxy_light066.csv)

**29 December 2026.** In ten preselected development tracks, eight galaxies on five tracks gained at least 10% simulated flux even though their centers missed the lensing strip. In a separate observed cutout, one of three galaxy models left a large residual after fitting. [Illustrated paper appendix](paper/figures/finite_source_appendix.pdf) · [Methods and measurements](docs/independent_validation.md#finite-source-and-subtraction-tests-on-066--29-december-2026)

**23 December 2026.** On 65 adjoining groups of Hubble patches, requiring support at both ends recovered 59 of 65 bright simulated paths with three doubles. Summing weights recovered 16. The new method also flagged 14 of 65 deliberately misaligned scenes. None of the four alerts on unmodified images had support in the seven testable neighboring directions. These are development results, with no confirmed cosmic string.

**Pilot b939bfd127ee · COSMOS ACS tile 066**  
Can image similarity improve recovery of simulated straight strings at the same field-level false-alarm rate?

The pilot cannot establish an equal-rate win. Of 567 simulated paths with at least two resolved pairs, geometry recovered 2 and similarity recovered 342. On untouched fields the alarm counts were 1/80 and 6/80. The geometry threshold required 19 supports for a six-pair injection. Extended light produced many extra peaks. These are measurements of a detector under stress. There is no discovery claim.

## Shared light and source density

[Read the revised paper](paper/Cosmic_String_Pilot.pdf) or [inspect the data and next experiments](docs/regions_and_population.md). On tile 066, a connected-light warning kept 81 of 83 correctly recovered short paths, versus 14 for a span check. This development result needs new sky. Only 597 of 29,300 trial strips 0.8 arcsec wide contained at least two selected galaxy centers. The 29,300 placements reuse 293 windows. Six-source injections probe a deliberately dense case.

## Short paths on a new Hubble field · 22 December 2026

[Tile 099 test and alert review](docs/span099.md) covers 600 evaluations on 180 new patches. The span check removed 58 of 60 straight streak alerts and 56 of 60 curved streak alerts. It also dropped 48 of 55 recovered short paths. The seven survivors relied on unrelated pairs. Use span as a review flag. Three alerts on untouched sky remain unconfirmed.

## How we test on Hubble images

[Follow a real patch through the search](docs/how_hubble_testing_works.md). On 90 development backgrounds, a minimum span check reduced alarms on images with artificial trails from 90 to four while preserving all 49 simulated recoveries. This test used the same sky in three conditions. The follow-up on tile 099 above shows why the apparent lack of losses depends on the simulated path length.

## New Hubble field · 22 December 2026

[Read the component study and independent review](docs/transfer089.md) · [Protocol](docs/transfer_protocol.md) · [All simulated paths](results/injections089.csv) · [All controls](results/control089.csv)

On tile 089, similarity localized 79 of 150 simulated paths and geometry localized 57. The alarm-rate equivalence test failed. Geometry needed more detections than 126 images contained. All 20 detections in the strongest similarity alarm fell along one narrow streak. The comparison remains exploratory.

## Research audit · 22 December 2026

[Read the audit, corrections and replay steps](docs/council_review.md) · [Scoring equations](docs/scoring.md) · [Empirical curves](results/review_curves.csv)

At four alarms per 80 observed windows, the saved rankings localized 4–7 of 750 simulated paths for geometry and 342 for similarity. This retrospective comparison cannot isolate the effect of weighting. Reversing the pair list changed 30 of 100 localization decisions in a new wide-separation simulation. A separate prototype uses general-graph matching and explicit ties. It has no calibrated alarm threshold.

The expanded COSMOS2020 screen covers 544 fitting galaxies. Only 11/58 close pairs have two unique positions. The audit includes 500 controlled flux measurements, shifted-position controls and all 100 new simulated paths.

## Earlier results

[Masking neighboring sources](results/neighbor_sky.md) recovered two more close pairs in the original 100 fitting windows. It also added 86 detections without a catalog counterpart. The detector is unchanged. The [expanded data collection](datasets/README.md) includes three disjoint cones and a counterpart screen for all 544 selected galaxies on those windows.

## Weight map check

[Weight maps and galaxy selection](results/selection_066.md) covers 193 development windows on tile 066. The new rule reduced unmatched detections from 3,743 to 2,942 but lost four complete pairs. All four losses involve three galaxies whose measured brightness depends strongly on the local background estimate. The original detector remains in place. This follow-up is separate from the five-page draft.

## Research follow-up

Start with [the paper guide](PAPER_GUIDE.md) and [working draft with the finite-source appendix](paper/Cosmic_String_Pilot.pdf). The editable source is [manuscript.tex](paper/manuscript.tex). The first pilot and its alarm-rate limitation are unchanged.

The source experiment found both members of 76/114 close galaxy pairs with filtered Photutils and 51/114 with the peak detector. This development comparison does not measure cosmic string recovery.

On [independent tile 069](results/validation_069.md), the filtered detector matched 60/89 pairs and peaks matched 55/89. The difference of 5.6 percentage points has a 95% interval from −4.4 to +15.8. The improvement remains uncertain. None of the methods met the two-way catalog agreement goal.

The [dataset guide](datasets/README.md) covers 26 supporting downloads, 81 ACS mosaic tiles and 577 pointings with paired weight maps. The [pair table](results/pairs_069.csv) and [per-window results](results/validation_069.csv) are available without downloading survey images.

### Run the follow-up

In the Python 3.12 environment from the setup below, install both requirement files before running the tests. A normal TeX Live or MacTeX installation with pdfLaTeX is needed only to recompile the PDF.

```sh
python -m pip install -r requirements.txt -r requirements-research.txt
python tools/fetch_releases.py
python -m src.paired_dev
python paper/figures.py
python paper/build.py
python -m pytest -q
```

The repository includes saved check tables and the observed window used in Figure 2. The fetch script downloads both astronomical source distributions, AASTeX and ulem. The fetch script verifies existing archives and fetches missing ones. To rerun extraction on the original tile, first reproduce ingestion and the development split, then run these in order.

```sh
python -m src.development
python -m src.filter_study
python -m src.paired_dev
```

The first command compares three algorithms. The second fixes the aperture threshold on 100 development windows before measuring the other 193. The last computes paired intervals. No follow-up script opens the old test windows for detector selection. For a new experiment, use a fresh work directory and distinct test fields. Preserve the recorded locks.

## Start here

Generate the offline review with the survey commands below. The [methods draft](docs/methods_paper.md), [validation warning](results/diagnostic.md), [progress](PROGRESS.md) and [decisions](DECISIONS.md) explain the limits. The immutable raw downloads remain outside Git.

Use Python 3.12 in the project folder. Commands below use a Mac or Linux shell.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt -r requirements-research.txt
python -m src demo
python -m streamlit run app/explorer.py
```

The one-command demo after installation runs offline. It draws a SIMULATED scene from configs/demo.json, injects a path, redetects both images, searches them and writes FITS, Parquet, JSON and a marked PNG in data/processed/seed-demo. The original physics calculation still runs with `python lensing.py`. In the explorer, choose seed-demo for the toy. Additional Hubble examples require the processed review files from a full run. A clicked path highlights its pairs. Choose Evidence and focus a source to center the native map. Review tags live in reviews/ outside the scores.

```sh
python -m pytest -q
python -m src.figures
```

Full-tile tests skip when their input files are absent. The repository includes the measured tables, plots and processed positions needed to check the paper. Full review frames can be regenerated below.

## Reproduce the survey run

Use a **fresh output directory** to keep the frozen release intact. The Gator comment header changes with each request, so the new raw hash, time and run ID may differ. Row changes fail closed. Never replace the packaged lock or reselect thresholds after seeing its test results.

```sh
mkdir rerun
cp -R src configs lensing.py rerun/
cd rerun
mkdir -p data/raw data/processed results
python -m src archive
python -m src ingest
python -m src.fields
python -m src.catalog
python -m src benchmark
python -m src grid
python -m src.calibration
python -m src.diagnostic
python -m src.metrics
python -m src.figures
python -m src.provenance 9
python -m src.provenance 30012
python -m src gallery
```

The archive command needs curl, internet access and at least 6 GB free. Reserve 10 GB. It fetches only the pinned 066 gzip by validated byte ranges and the exact cone query in configs/run_config.yaml. Raw files are sealed read-only. The WCS gate stops image comparisons at a median shift of one pixel. Stop the sequence if any command fails. The local budget check requires the ten timing records and 2 GB of remaining space. It selects five repetitions and 99 mock controls on slow machines. The published figures and integration checks assume the full grid. Resume a stopped grid with the same command and unchanged lock. Each shard is written atomically under data/processed/RUN_ID.

To trace a candidate locally run `python -m src.provenance SEED` after the grid. Use a numeric seed from results/trials.csv or results/controls.csv. The replay verifies scores, exports the FITS window and mask, and records pair indices, positions and WCS in data/processed/seed-SEED. The demo WCS is fictional. Real windows use zero-based ACS pixel centers. Never mix the demo or development example into calibration.

## Archive references

[IRSA tiles](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/) · [Catalog definitions](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html) · [Gator](https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query) · [GOODS search](https://arxiv.org/abs/0803.0027) · [COSMOS search](https://arxiv.org/abs/1008.0426)

## Verification and review

Run `python -m src.audit` to recompute summary values from Parquet and validate CSV, plot, seed and lock consistency. It also verifies raw hashes when the three files are present. The source lock excludes optional post-run diagnostics. The offline release includes processed example frames and clean source tables. The 400 MiB tile mask regenerates during ingestion.

Only in the full archive workspace, run `python -m src.profile` for equivalence timings, `python -m src.ablate` for development variants, and `python -m src.triage` for wide views. Optional independent, registered FITS files go in data/bands/. This hook reports center coverage only. Any cross-band interpretation requires separate verification. See [triage](results/triage.md) and [development ablations](results/ablations.md).
