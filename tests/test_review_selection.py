import json

import pandas as pd
import pytest

from src import review_selection as review


def test_original_screen_replays_offline(monkeypatch, capsys):
    monkeypatch.setattr(review, 'MASK', review.OUT / 'offline-mask-absent.fits')
    review.main()
    assert 'Mask not reverified' in capsys.readouterr().out
    saved = json.loads(review.RESULT.read_text())
    assert (saved['rows_before_flags'], saved['rows_after_flags']) == (586, 544)
    assert saved['mask']['masked'] == 0 and saved['mask']['checked'] == 586
    for key, expected in [('before_flags', [11,12,31,50]), ('after_flags', [3,3,17,35]),
                          ('both_in_footprint', [2,2,14,27]), ('both_unique_cosmos2020', [0,0,0,11])]:
        assert [b[key] for b in saved['by_separation']] == expected
        assert sum(expected) == saved['all_pairs'][key]
    assert saved['selected_pair_members'] == dict(total=106, covered=84, unique_cosmos2020=40)
    assert saved['other_selected'] == dict(total=438, covered=311, unique_cosmos2020=263)


def test_no_cross_boundary_pairs():
    rows = pd.DataFrame(dict(field=[0,0,0,1], id=[9,5,3,2], x=[0,5,12,15], y=[0]*4))
    pairs = review.enumerate_pairs(rows)
    assert list(zip(pairs.id1, pairs.id2)) == [(3,9), (3,5)]


def test_ambiguous_association_is_rejected():
    rows = review.sample()
    cones = pd.read_csv(review.CONES)
    idx = cones[cones.cosmos2020c.str.isdigit() & (cones.cone == 'north')].index
    cones.loc[idx[1], 'cosmos2020c'] = cones.loc[idx[0], 'cosmos2020c']
    with pytest.raises(ValueError, match='invalid association'):
        review.summarize(rows, cones, pd.read_csv(review.PAIRS))
