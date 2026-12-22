import json

import numpy as np
import pytest

from src.base import RES
from src.review_statistics import audit, bootstrap_cutoffs, discordance_interval, paired


def test_sparse_discordance():
    radius = 1 - .0125**(1/50)
    assert discordance_interval(0, 0, 50) == pytest.approx([-radius,radius])
    assert discordance_interval(0, 50, 50) == pytest.approx([1-2*radius,1])
    assert discordance_interval(50, 0, 50) == pytest.approx([-1,-1+2*radius])
    with pytest.raises(ValueError):
        discordance_interval(3, 4, 6)
    with pytest.raises(ValueError):
        paired([1,0],[1])


def test_tail_ties_and_variable_replicate_counts():
    scores = np.array([0]*16+[2]*4+[1]*19+[3]*5)
    ids = np.repeat([0,1],[20,24])
    counts = np.array([[1,1],[2,0],[0,2]])
    for cut, freq in zip(bootstrap_cutoffs(scores,ids,counts), counts):
        expanded = np.repeat(scores,freq[ids])
        for s in [0,1,2,2.5,3,4]:
            p = (1+sum(expanded>=s))/(len(expanded)+1)
            assert (s>cut) == (p<=.05)


def test_checked_supplement():
    data = audit()
    assert data == json.loads((RES/'review_statistics.json').read_text())
    assert data['stages']['distinct_windows'] == 279
    for method, hits, passed, recovered in [('A',201,45,2), ('B',344,515,342)]:
        row = data['stages'][method]
        assert (row['localized'],row['above_cut'],row['recovered']) == (hits,passed,recovered)
        assert row['above_cut_without_localization'] == passed - recovered
        assert row['localized_below_or_at_cut'] == hits - recovered
    alarm = data['alarm_comparison']
    assert (alarm['A_only'],alarm['B_only'],alarm['both'],alarm['neither']) == (1,6,0,73)
    assert alarm['exact_mcnemar_p'] == .125
    assert alarm['ci95'] == pytest.approx([-.05320506,.16851502])
    assert len(data['cells']) == 15 and data['degenerate_cells'] == 7
    for c in data['cells']:
        assert c['ci95'][0] <= c['B_minus_A'] <= c['ci95'][1]
        assert c['ci95'][0] < c['ci95'][1]
    assert data['distinct_mock_windows_above_cut']=={'A':11,'B':12}
    sim = data['calibration_sensitivity']
    assert sim['fields'] == 205
    assert sim['A']['cutoff'] == [12,18,25]
    assert sim['B']['recovered'] == [341,342,342]
