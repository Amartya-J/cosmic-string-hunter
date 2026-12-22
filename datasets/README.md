# Supporting datasets for Cosmic String Hunter

The [manifest](manifest.json) pins 26 small [IRSA](https://irsa.ipac.caltech.edu/data/COSMOS/overview.html) downloads totaling 14,584,599 bytes. These are catalog tables, archive listings and release notes. No image pixels or candidate rankings are included. The counterpart screen uses the tables independently of the detector.

Run from the repository root with curl and the project's Astropy environment.

```sh
python datasets/fetch.py
python datasets/fetch.py --offline
```

The first command retrieves missing files under the ignored `datasets/cache/` directory. Both commands parse all IPAC tables, verify hashes and check both CSVs against the archive listings. Read tables with `astropy.table.Table.read(path, format="ascii.ipac")`. Astropy warns about the archive's flux unit spelling `erg/cm**2/s` in the 2019 group catalog.

The manifest records URLs, original byte counts, UTC retrieval times, SHA-256 hashes and table schemas. Gator adds a new timestamp and job path to each response. For those 18 tables the verifier checks the schema and data body hash after excluding backslash-prefixed metadata lines and normalizing newlines. Any changed content requires review before updating the snapshot.

## First priority for image validation

Use the paired weight map for each science image. **Zero weight means no usable observation**, even if the science pixel is finite. Confirm matching shape, WCS and release before applying masks. The [ACS v2 notes](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_2.0/ACS_INFO_2.0.txt) describe the inverse-variance maps and 0.03 arcsec pixel scale.

| Downloaded directory index | Paired products | How to use it |
|---|---:|---|
| [acs_tiles.csv](acs_tiles.csv) · [IRSA base URL](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/) | 81 | Full-resolution F814W mosaic tiles. The compressed weights alone for 066 and 069 are about 1.4G and 834M. |
| [acs_pointings.csv](acs_pointings.csv) · [IRSA base URL](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_2.0/I/) | 577 | Unrotated coadds for detector-frame artifact checks. Their exposures can also contribute to mosaic tiles. |

Append either filename to the corresponding base URL. Sizes are approximate archive labels. Treat archive keys as strings. A pointing key encodes a rounded position, so use the FITS WCS for footprints. Product counts do not measure independent sky area.

## Downloaded catalogs

The 18 [Gator](https://irsa.ipac.caltech.edu/applications/Gator/) queries use three disjoint 90 arcsec cones on the 066 development band at x = 3350 and y = 3650, 10240 and 16830. The [manifest](manifest.json) records exact coordinates, hashes, returned columns and counts. The original central cone uses the catalog ID as filename. The other two add south_ or north_. Catalogs overlap in population, so 9,386 rows do not imply 9,386 different objects.

| Catalog ID | South | Center | North | Use |
|---|---:|---:|---:|---|
| acs_iphot_sep07 | 1,251 | 1,488 | 1,505 | ACS photometry and sizes |
| cosmos_morph_zurich_1 | 175 | 231 | 182 | Morphology and quality flags |
| cosmos2020c | 968 | 1,205 | 1,191 | Colors and photometric redshifts |
| cosmos_deimos | 12 | 26 | 27 | Spectroscopy and quality |
| cosmoswlsc | 266 | 432 | 403 | Weak lensing and shear |
| gaia_dr3_source | 10 | 8 | 6 | Foreground stars and proper motions |

Run `python datasets/counterparts.py` after downloading. The [source table](../results/fit_counterparts.csv) covers 544 selected galaxies in the first 100 development windows. The [pair table](../results/fit_pair_coverage.csv) records coverage for 58 close pairs. Each association needs exactly one entry within 0.5 arcsec in both directions, using all ACS cone rows. The 1 arcsec margin protects the reverse search. Numbers in catalog columns are zero-based row indices in the named cone table. A value of −1 in the ACS column or outside elsewhere means beyond this footprint. None means no nearby row and ambiguous means a nonunique neighborhood.

Of 395 galaxies in the usable footprint, 303 have a unique COSMOS2020 position, 20 have ambiguous matches and 72 have none. Of 45 pairs inside, 11 have unique positions for both members. This is a coverage screen. Check flags, angular resolution, proper motion, redshift quality and blending before drawing physical conclusions. No association enters the scores.

The remaining five tables cover the wider field. Keep them isolated from calibration and test scores during development.

| File and source | Rows | Use and limitation |
|---|---:|---|
| [deimos_redshifts.tbl](https://irsa.ipac.caltech.edu/data/COSMOS/tables/deimos/) | 10,770 | Full DEIMOS identifications. The cone above samples the same survey. |
| [deimos_masks.tbl](https://irsa.ipac.caltech.edu/data/COSMOS/tables/deimos/) | 102 | Spectroscopic slit-mask metadata for targeting checks. Use ACS weights for pixel coverage. |
| [zcosmosdr3.tbl](https://irsa.ipac.caltech.edu/data/COSMOS/tables/spectra/) | 20,689 | Index of spectra and HST cutout links. It contains positions and links only. Resolve repeated targets across surveys. |
| [groups.tbl](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_xgroups_colDescriptions.html) | 183 | George et al. 2011 group environments, restricted to z < 1 and XFLAG ≤ 3 in this file. |
| [groups_2019.tbl](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_xraygrp_colDescriptions.html) | 247 | Gozaliasl et al. 2019 X-ray groups, masses and radii. Cross-match overlapping systems before counting. |

## Additional archives to access on demand

| Archive | Purpose and independence |
|---|---|
| [CANDELS EGS](https://archive.stsci.edu/hlsp/candels/egs-images) and [UDS](https://archive.stsci.edu/hlsp/candels/uds-images) | Priority external fields. Select matched ACS science and weights by filter. Record pixel scale, PSF and depth before defining a field-level calibration. |
| [GOODS](https://archive.stsci.edu/prepds/goods/), [Hubble Legacy Fields](https://archive.stsci.edu/prepds/hlf/) and [XDF](https://archive.stsci.edu/prepds/xdf/) | Deep external tests. Count overlapping GOODS-S reductions and nested XDF sky together. |
| [COSMOS-Web and CANDELS COSMOS](https://irsa.ipac.caltech.edu/data/COSMOS/overview.html) | Check counterparts in other bands. Shared sky makes these follow-up data. |
| [Faure et al. J/ApJS/176/19](https://vizier.cds.unistra.fr/cgi-bin/VizieR-3?-source=J%2FApJS%2F176%2F19) | Known conventional strong-lens candidates for reviewing confounders. Keep their labels separate from simulated strings. |

Before scoring, freeze the development, calibration and test footprints on the sky. Group overlapping cutouts, objects and shared parent exposures into the same split. If an auxiliary veto changes a score, recalibrate the full search and evaluate it on reserved sky. No catalog here establishes cosmic-string ground truth.

For publication cite [COSMOS, DOI 10.26131/IRSA178](https://doi.org/10.26131/IRSA178), the relevant catalog teams and the ACS release papers (Koekemoer et al. 2007 and Massey et al. 2010). Prior searches in [COSMOS](https://arxiv.org/abs/1008.0426) and [GOODS](https://arxiv.org/abs/0803.0027) provide survey-specific comparisons.

## Additional COSMOS2020 coverage

Run `python datasets/extend_fit.py` to download 14 more catalog tables for the 149 fitting galaxies outside the three initial footprints. Use `--offline` to validate the cached tables and reproduce the [supplement](../results/fit_supplement.csv). The separate [query manifest](supplement.json) pins the actual center, radius, query URL, schema, row count, download time and hashes. The 14 overlapping tables contain 13,532 records before deduplication. Do not add those records to the original population count. Together the two manifests address 40 files.

The footprint centers were chosen using only uncovered coordinates. For each previously missing ACS entry we require a one-arcsecond edge margin, check consistency where cones overlap and use the table with the greatest margin. The matching radius remains 0.5 arcseconds. The reverse check uses the full buffered ACS list, including excluded galaxies. Row numbers index the indicated query table from zero. The supplement reports 123 unique, 10 ambiguous and 16 absent matches. Together there are 426 unique, 30 ambiguous and 88 absent matches among 544. Complete pairs remain 11/58, with zero among 23 pairs at or below one arcsecond. Positions alone do not establish physical identity, redshift agreement or lensing.
