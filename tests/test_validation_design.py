import json
from itertools import combinations
import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from src.base import RES, digest
from src.opportunity066 import counts, PLAN, P, S, native
from src.validation_headers import gaps


def test_outside_middle_and_floor():
    pos = np.array([-21., -20., 19., 20.])
    hit = np.array([[1,0,0,1],[0,1,0,1],[1,0,1,0]], bool)
    result = counts(hit, pos, 120, np.array([.20,.2,.199,.21]))
    assert result['raw_ends'] == result['ends'] == 1
    assert result['two'] == result['third_span'] == 2
    assert counts(hit, pos, 120, np.ones(4), False)['zero'] == 3
    assert counts(hit[:, :0], pos[:0], 120, pos[:0])['zero'] == 3


def test_validate_gaps():
    meta = json.loads((RES/'validation_headers.json').read_text())
    assert meta['plan_sha256'] == digest(PLAN)
    sky = {k:SkyCoord(*v, unit='deg') for k,v in P['previous'].items()}
    expected = P['calibration']+P['validation']
    assert len(set(expected)) == len(expected) == 9
    assert set(expected).isdisjoint(sky)
    for k,v in meta['candidates'].items():
        sky[k] = SkyCoord(*v['center_icrs_deg'], unit='deg')
        assert k in P[v['role']] and v['padded_radius_arcsec'] <= 441
        assert v['max_grid_error_px'] < .01
    assert gaps(sky, expected) == meta['gap_arcsec']
    assert len(meta['gap_arcsec']) == 72
    assert min(meta['gap_arcsec'].values()) == meta['minimum_gap_arcsec'] > 5
    with pytest.raises(ValueError):
        gaps(dict(a=sky['066'], b=sky['066']), ['b'])


def test_counts_replay_and_reconciliation():
    meta = json.loads((RES/'opportunity066.json').read_text())
    assert meta['plan_sha256'] == digest(PLAN)
    assert meta['rows_sha256'] == digest(RES/'opportunity066.csv')
    tab = pd.read_csv(RES/'opportunity066.csv')
    assert (tab.zero+tab.one+tab.two == tab.n).all()
    assert (tab.ends <= tab.third_span).all() and (tab.third_span <= tab.span).all()
    assert (tab.span <= tab.two).all() and (tab.two <= tab.raw_two).all()
    assert (tab.ends <= tab.raw_ends).all()
    for row in meta['results']:
        a = tab[(tab['mode']==row['mode']) & (tab.model==row['model']) & (tab.length==row['length'])]
        for k in ['n','zero','one','two','ends','span','third_span','raw_two','raw_ends']:
            assert a[k].sum() == row[k]
        for k in ['n','ends','span']:
            assert (a[k]>0).sum() == row['windows_'+k]
    full = tab[tab.length == 120].sort_values(['field','model'])
    prior = pd.read_csv(RES/'length066.csv').query('length == 120').sort_values(['field','model'])
    np.testing.assert_array_equal(full[['n','raw_two']].values, prior[['n','two_plus']].values)
    c = pd.read_csv(RES/'length_sources066.csv')
    fields = pd.read_csv(RES/'link_fields066.csv')
    pd.testing.assert_frame_equal(pd.DataFrame(native(c, fields)), tab.iloc[:len(fields)*4])


def test_pilot_against_all_sources():
    meta = json.loads((RES/'opportunity066.json').read_text())
    assert meta['pilot_sha256'] == digest(RES/'pilot_lines066.csv')
    cases = pd.read_csv(RES/'pilot_lines066.csv', keep_default_na=False)
    assert cases.field.nunique() == len(cases) == 10
    assert cases.kind.value_counts().tolist() == [2]*5
    c = pd.read_csv(RES/'length_sources066.csv')
    seen = set()
    for row in cases.itertuples():
        # Independent complex-plane rotation, without the rectangular preselection.
        z = ((c.x-row.x)+1j*(c.y-row.y))*S*np.exp(-1j*row.normal_rad)
        raw = (c.lp>0) & (abs(z.values.real-row.offset_arcsec)<=c.lp/2) & (abs(z.values.imag)<=60)
        ids = set(c.id[raw])
        assert seen.isdisjoint(ids) and len(ids) == row.raw
        assert ids == set(map(int,filter(None,row.raw_ids.split('|'))))
        seen.update(ids)
        t = z.values.imag[raw & (c.lp>=.2)]
        assert len(t) == row.usable
        if len(t)<2:
            assert row.kind == ['empty','single'][len(t)]
        else:
            opposite = any(min(a,b)<-20 and max(a,b)>=20 for a,b in combinations(t,2))
            wide = any(abs(a-b)>=40 for a,b in combinations(t,2))
            assert row.kind == ('ends' if opposite else 'interior' if wide else 'compact')
