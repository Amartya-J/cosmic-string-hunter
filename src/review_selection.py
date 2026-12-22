"""Post hoc selection audit. No detector scores, thresholds or held-out fields enter.

Run python -m src.review_selection with the original 066 mask to regenerate.
Without the mask the command verifies the saved counts against the published
reference and original three-cone tables, conditional on the saved mask check.
"""
import json

import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree

from .base import OUT, RES, digest, save

RESULT = RES / 'review_selection.json'
MASK = OUT / 'mask.fits'
CONES = RES / 'fit_counterparts.csv'
PAIRS = RES / 'fit_pair_coverage.csv'
EDGES = (0.5, 0.6, 1.0, 1.6)
SCALE = 0.03


def sample():
    """Apply the original border and galaxy cuts except flags and mask."""
    lock = json.loads((RES / 'selection_lock.json').read_text())
    table = OUT / 'reference.parquet'
    split = RES / 'splits.json'
    if digest(table) != lock['inputs'][table.name] or digest(split) != lock['splits']:
        raise ValueError('reference or partition changed')
    ref = pd.read_parquet(table)
    ref = ref[(ref.mu_class == 1) & ref.mag_auto.between(18, 26)
              & ref.flux_radius.between(2, 25) & ref.magerr_auto.between(0, .2)]
    parts = []
    for field, (x, y) in enumerate(json.loads(split.read_text())['dev'][:100]):
        inside = ref.x.between(x + 12, x + 499) & ref.y.between(y + 12, y + 499)
        parts.append(ref.loc[inside, ['id', 'x', 'y', 'flags_col']].assign(field=field))
    rows = pd.concat(parts, ignore_index=True)
    if not rows.id.is_unique or len(parts) != 100 or rows.x.max() >= 6700:
        raise ValueError('unexpected development footprint')
    return rows


def verify_mask(rows):
    """Prove that omitting the unavailable mask in an offline replay is harmless here."""
    expected = json.loads((RES / 'selection_lock.json').read_text())['inputs'][MASK.name]
    if digest(MASK) != expected:
        raise ValueError('changed mask')
    with fits.open(MASK, memmap=True) as hdus:
        usable = hdus[0].data[rows.y.round().astype(int), rows.x.round().astype(int)]
    if not np.all(usable > 0):
        raise ValueError('masked candidate present, need an explicit mask in replay')
    return dict(sha256=expected, checked=len(rows), masked=0)


def enumerate_pairs(rows):
    records = []
    for field, group in rows.groupby('field'):
        xy = group[['x', 'y']].to_numpy()
        ids = group.id.to_numpy()
        for i, j in sorted(cKDTree(xy).query_pairs(EDGES[-1] / SCALE)):
            sep = float(np.linalg.norm(xy[i] - xy[j]) * SCALE)
            if sep >= .2:
                records.append((field, min(ids[i], ids[j]), max(ids[i], ids[j]), sep))
    return pd.DataFrame(records, columns=['field', 'id1', 'id2', 'arcsec'])


def summarize(rows, cones, published):
    kept = rows[rows.flags_col == 0]
    keys = ['field', 'id']
    if not kept.set_index(keys).index.sort_values().equals(cones.set_index(keys).index.sort_values()):
        raise ValueError('original cone population changed')
    covered = cones.cone != 'outside'
    unique = cones.cosmos2020c.astype(str).str.isdigit()
    if (unique & ~covered).any() or cones[unique].duplicated(['cone', 'cosmos2020c']).any():
        raise ValueError('invalid association')
    pairs = enumerate_pairs(rows)
    pairs['kept'] = pairs.id1.isin(kept.id) & pairs.id2.isin(kept.id)
    for name, status in [('covered', covered), ('two_unique', unique)]:
        ids = set(cones.loc[status, 'id'])
        pairs[name] = pairs.kept & pairs.id1.isin(ids) & pairs.id2.isin(ids)
    cols = ['field', 'id1', 'id2']
    expected = published.copy()
    expected[['id1', 'id2']] = np.sort(expected[['id1', 'id2']].values, axis=1)
    actual = pairs.loc[pairs.kept, expected.columns]
    pd.testing.assert_frame_equal(actual.sort_values(cols).reset_index(drop=True),
                                  expected.sort_values(cols).reset_index(drop=True),
                                  rtol=0, atol=1e-10)

    def counts(frame):
        return dict(before_flags=len(frame), after_flags=int(frame.kept.sum()),
                    both_in_footprint=int(frame.covered.sum()),
                    both_unique_cosmos2020=int(frame.two_unique.sum()))

    selected = pairs[pairs.kept]
    member = cones.id.isin(set(selected.id1) | set(selected.id2))

    def sources(subset):
        return dict(total=int(subset.sum()), covered=int((subset & covered).sum()),
                    unique_cosmos2020=int((subset & unique).sum()))

    bins = []
    for k, high in enumerate(EDGES):
        low = EDGES[k - 1] if k else .2
        in_bin = (pairs.arcsec > low) if k else (pairs.arcsec >= low)
        bins.append(dict(upper_arcsec=high, **counts(pairs[in_bin & (pairs.arcsec <= high)])))
    return dict(rows_before_flags=len(rows), rows_after_flags=len(kept), all_pairs=counts(pairs),
                by_separation=bins, selected_pair_members=sources(member),
                other_selected=sources(~member),
                min_two_unique_arcsec=float(pairs.loc[pairs.two_unique, 'arcsec'].min()))


def main():
    rows = sample()
    report = dict(tile='066', role='post hoc audit of first 100 fitting windows only',
                  scope='Same galaxy cuts and original usable mask. Flagged rows are not ground truth.',
                  bins='[0.2,0.5], (0.5,0.6], (0.6,1.0], (1.0,1.6] arcsec. Pairs can share galaxies.',
                  screen='Original three cones with a 1 arcsec margin and reciprocal 0.5 arcsec uniqueness.',
                  inputs={p.name: digest(p) for p in (CONES, PAIRS)},
                  **summarize(rows, pd.read_csv(CONES), pd.read_csv(PAIRS)))
    if MASK.exists():
        report['mask'] = verify_mask(rows)
        save(RESULT, report)
        print('Saved audit after checking the original mask.')
    else:
        previous = json.loads(RESULT.read_text())
        check = previous.pop('mask')
        if previous != report or check['checked'] != len(rows) or check['masked'] != 0:
            raise ValueError('offline audit drift')
        print('Reproduced counts using the recorded mask check. Mask not reverified.')


if __name__ == '__main__':
    main()
