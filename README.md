# Cosmic String Hunter

Can galaxy image similarity improve a geometric search for cosmic string lensing at a fixed false-alarm rate?

A straight cosmic string could produce multiple pairs of nearly identical galaxy images along a shared path. This project will compare two ways of finding that pattern in Hubble COSMOS images.

**Status** · The starter model predicts angular splitting. No telescope data has been analyzed and no candidates have been identified.

## Run locally

Python 3.10+ with the standard library is enough.

```sh
git clone https://github.com/Amartya-J/cosmic-string-hunter.git
cd cosmic-string-hunter
python3 lensing.py
python3 -m unittest -v
```

The example predicts 0.2592 arcseconds, or 8.64 pixels at 0.03 arcseconds per pixel. This assumes a straight static string perpendicular to the line of sight, dimensionless tension of 10⁻⁷ and a distance ratio of 0.5. Blending can still hide a pair at this spacing.

## Research milestones

- [x] Implement and test the idealized angular splitting model.
- [ ] Match one [Hubble ACS tile](https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/) to the [ACS catalog](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html). Record provenance and check sky coordinates.
- [ ] Find candidate paths using independent galaxy pairs and their perpendicular bisectors.
- [ ] Compare geometry alone with a version that also scores image similarity.
- [ ] Inject simulated paths and measure recovery on held-out regions at the same field-level false-alarm rate.
- [ ] Build an interactive sky map with paired cutouts, residuals and separate simulation overlays.

Keep local observations in `data/` and generated results in `outputs/`. Both directories are ignored by Git.

## Prior work

The [GOODS](https://arxiv.org/abs/0803.0027) and [COSMOS](https://arxiv.org/abs/1008.0426) studies provide benchmarks. A high-scoring alignment requires independent follow-up before any physical interpretation.
