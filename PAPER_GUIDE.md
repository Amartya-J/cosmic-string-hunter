# What belongs in the paper

This package contains a working astronomy manuscript for mentor review. The manuscript examines source detection, alarm calibration, repeated matches in extended light and real source density. Christiansen and colleagues already applied image correlation to COSMOS. The second-tile check concerns detection of catalog doubles. It cannot be substituted into the earlier path experiment.

## How to read the draft

| Part | What the reader should learn | Project evidence |
|---|---|---|
| Title and byline | What was tested, in what data, and who takes responsibility | Page 1 uses the project name until authorship is confirmed. |
| Abstract | Question, sample, methods, numerical answer and main limitation in one paragraph | Page 1, fewer than 250 words |
| Introduction | Physical prediction, prior search and unresolved question | Equation 1, Christiansen et al. 2011 |
| Observations | Archive, instrument, tile, cuts, masks, coordinate system, noise and sky area | Page 1, configs/run_config.yaml and results/ingest.json |
| Methods | Which effects were simulated, how the two rankings differ and how to reproduce the search | Page 2 and docs/methods_paper.md |
| Statistical design | Unit of analysis, independent regions, reused fields, thresholds, ties, recovery rule and uncertainty | Pages 2–4, results/lock.json and results/filter_lock.json |
| Results | Raw numerators and denominators, uncertainty, field alarms and representative failure modes | Figures 1–7 and Tables 1–6 show simulations and observations separately. |
| Independent validation | Does the detector gain carry over to other sky? | Page 4 and [the complete comparison](results/validation_069.md). The interval includes zero. |
| Transfer experiments | What happens with a common matching algorithm and a minimum span? | Page 5, tiles 089 and 099, Table 3 |
| Development diagnostics | Can one region dominate a line, and how often do several centers lie inside a short strip? | Pages 6–7, Figure 4, Table 4 and [analysis notes](docs/regions_and_population.md) |
| Longer lines | How does length affect center counts, recovery and accidental alignments? | Pages 8–10, Figures 5–6, Tables 5–6 and [continuation results](docs/linked_search.md) |
| Discussion | What else could explain the difference and what a new experiment would need to resolve | Page 11, Figure 7, Galaxy Zoo control images and limitations |
| Back matter | Data and software access, actual contributions, funding, facilities, AI assistance and references | Page 12 with eleven references. Confirm human contributions before submission. |
| Reproducibility material | Config, seeds, exact inputs, source versions, scripts and machine-readable results | README.md, results/, tools/upstream.json and datasets/manifest.json |

## Sources and decisions

The [AAS manuscript instructions](https://journals.aas.org/manuscript-preparation/) explain the required components. The [AASTeX distribution](https://journals.aas.org/aastex-package-for-manuscript-preparation/) includes the author template. The draft uses version 7.0.2, line numbers and three original data figures. The section titles reflect this experiment. Journal-specific requirements can change.

- [COSMOS archive](https://irsa.ipac.caltech.edu/data/COSMOS/overview.html) and [dataset DOI](https://doi.org/10.26131/IRSA178) identify the public data. The original retrieval was through NASA/IPAC IRSA. Check [IRSA credit wording](https://irsa.ipac.caltech.edu/ack.html) and [STScI requirements](https://archive.stsci.edu/publishing/mission-acknowledgements) against the final source list. Verify exposure-level program IDs before naming them. The working draft credits the facilities in brief.
- [Christiansen et al.](https://doi.org/10.1103/PhysRevD.83.122004) provide the closest comparison. Their survey searched a vastly larger area. A higher score in this pilot is insufficient for discovery or a limit on string tension.
- The [AAS AI guidelines](https://journals.aas.org/author-llm-guidelines) address supervision, disclosure and human accountability. This is an AI-assisted working draft. Before submission, the human authors must independently check the records, inspect the images and references, take responsibility for the analysis, and write or revise the paper under their supervision. Keep a truthful description of assistance in the manuscript and submission. Resolve authorship, verified emails, affiliations, contribution statements, any funding and data release terms. No author identity, grant, peer review or public software DOI was inferred.

## Tools actually downloaded and used

- [SEP 1.4.1](https://github.com/sep-developers/sep) supplied background estimation and multilevel source extraction. On the first 100 development windows it matched both members of 22/58 close pairs. [API](https://sep.readthedocs.io/en/stable/api/sep.extract.html)
- [Photutils 3.0.0](https://github.com/astropy/photutils/tree/3.0.0) provided [watershed deblending](https://photutils.readthedocs.io/en/stable/api/photutils.segmentation.deblend_sources.html). It matched 39/58 close pairs on those windows. The later experiment checked a brightness filter against different development windows.
- The official AASTeX source archive, sample paper, bibliography style and [ulem](https://mirrors.ctan.org/macros/latex/contrib/ulem/ulem.sty) can be downloaded to tools/upstream with python tools/fetch_releases.py. Original licenses and notices remain in the releases. The astronomy libraries are source distributions from PyPI with verified release hashes, not Git clones. Install their pinned binary packages via pip. AASTeX and ulem have locally recorded checksums.

## Next defensible experiment

The [longer tracks and adjacent-patch check](docs/linked_search.md) exposed accidental matches at the opposite end. Measure how often a further detectable source is expected before using continuation to exclude an alert. Test connected-light warnings on new sky only after freezing them. The common matching solver has already been tested on tile 089, where the required alarm-rate equivalence failed. Keep every prior test unchanged.
