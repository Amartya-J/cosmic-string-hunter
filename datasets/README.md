# Supporting datasets for Cosmic String Hunter

The [manifest](manifest.json) pins 14 small [IRSA](https://irsa.ipac.caltech.edu/data/COSMOS/overview.html) downloads totaling 13,420,892 bytes. These are catalog tables, archive listings and release notes. No image pixels or candidate rankings are included. The existing experiments do not read this cache.

Run from the repository root with curl and the project's Astropy environment.

```sh
python datasets/fetch.py
python datasets/fetch.py --offline
```

The first command retrieves missing files under the ignored `datasets/cache/` directory. Both commands parse all IPAC tables, verify hashes and check both CSVs against the archive listings. Read tables with `astropy.table.Table.read(path, format="ascii.ipac")`. Astropy warns about the archive's flux unit spelling `erg/cm**2/s` in the 2019 group catalog.

The manifest records URLs, original byte counts, UTC retrieval times, SHA-256 hashes and table schemas. Gator adds a new timestamp and job path to each response. For those six tables the verifier checks the schema and data body hash after excluding backslash-prefixed metadata lines and normalizing newlines. Any changed content requires review before updating the snapshot.

## First priority for image validation

Use the paired weight map for each science image. **Zero weight means no usable observation**, even if the science pixel is finite. Confirm matching shape, WCS and release before applying masks. The [ACS v2 notes](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_2.0/ACS_INFO_2.0.txt) describe the inverse-variance maps and 0.03 arcsec pixel scale.

| Downloaded directory index | Paired products | How to use it |
|---|---:|---|
| [acs_tiles.csv](acs_tiles.csv) · [IRSA base URL](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/) | 81 | Full-resolution F814W mosaic tiles. The compressed weights alone for 066 and 069 are about 1.4G and 834M. |
| [acs_pointings.csv](acs_pointings.csv) · [IRSA base URL](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_2.0/I/) | 577 | Unrotated coadds for detector-frame artifact checks. Their exposures can also contribute to mosaic tiles. |

Append either filename to the corresponding base URL. Sizes are approximate archive labels. Treat archive keys as strings. A pointing key encodes a rounded position, so use the FITS WCS for footprints. Product counts do not measure independent sky area.

## Downloaded catalogs

The six [Gator](https://irsa.ipac.caltech.edu/applications/Gator/) queries use a fixed 90 arcsec radius around J2000 coordinates (150.03481492°, +2.20960420°). This is tile 066 pixel (3350, 10240), zero-based. The cone spans roughly x = 350–6350, inside the [development band](../src/fields.py). Only selected columns were requested. Each local filename is the catalog ID plus `.tbl`.

| ID and column reference | Rows | Use and limitation |
|---|---:|---|
| [acs_iphot_sep07](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html) | 1,488 | Check extraction, magnitude and size against the same ACS data used in the pilot. |
| [cosmos_morph_zurich_1](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_morph_zurich_colDescriptions.html) | 231 | Test whether extended or irregular objects split into peaks. Respect clean, unique and overlap flags. |
| [cosmos2020c](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos2020c_colDescriptions.html) | 1,205 | Inspect colors and photometric redshift uncertainties. One blended ground-based source can cover both ACS components. |
| [cosmos_deimos](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_deimos_colDescriptions.html) | 26 | Check spectroscopic compatibility after reviewing Q and Qf. Target selection limits coverage. |
| [cosmoswlsc](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmoswlsc_colDescriptions.html) | 432 | Investigate local shear and source selection. Shear does not label duplicate images. |
| [gaia_dr3_source](https://irsa.ipac.caltech.edu/data/Gaia/dr3/gaia_dr3_source_colDescriptions.html) | 8 | Develop bright-star masks. Propagate proper motions to the ACS observation epoch where possible. |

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
