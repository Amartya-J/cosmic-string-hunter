"""Characterization of the frozen pilot. Success here reproduces known defects."""
import json

import pytest

from src import review_search as audit


def test_same_positions_different_geometry_score():
    a, b = audit.order_case()
    assert sorted(a['x_arcsec']) == sorted(b['x_arcsec'])
    assert a['edges'] == b['edges'] == 5
    assert (a['geometry_score'], b['geometry_score']) == (2, 1)


def test_nonoptimal_greedy_weight():
    case = audit.greedy_case()
    assert case['similarity_score'] == 1.
    assert case['exact_at_zero'] == 1.5
    assert case['reported_drop'] == -.5
    assert len({v for edge in case['disjoint_edges'] for v in edge}) == 4


def test_bilinear_footprint_leak():
    a, b = audit.mask_case()
    assert a['accepted'] and b['accepted']
    assert b['stamp_sample'] - a['stamp_sample'] == pytest.approx(40.)
    assert a['correlation'] > .99 and b['correlation'] < .03


def test_tied_offset_changes_localization():
    case = audit.offset_case()
    for method in 'AB':
        a = case['grazing_first'][method]
        b = case['grazing_last'][method]
        assert a['theta_deg'] == b['theta_deg'] == 90
        assert a['score'] == b['score'] == a['supports'] == b['supports'] == 6
        assert a['rho_arcsec'] == pytest.approx(1.56) and b['rho_arcsec'] == 0.
        assert not a['localized'] and b['localized']


def test_saved_counterexamples():
    saved = json.loads((audit.RES/'review_search.json').read_text())
    assert saved == audit.report()
    assert saved['kind'] == 'SIMULATED'
