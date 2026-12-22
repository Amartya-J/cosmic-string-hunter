import json
import numpy as np
import pandas as pd
from src.neighbor_sky import mask_sky, groups, RING, RES, ROOT


def test_removes_neighbor_light():
    # SIMULATED test. Only the eastern part of the annulus is bright.
    a = np.zeros((72,72))
    a[24:49,24:49] = np.where(RING,np.arange(25)[None,:],0)
    flux = np.array([0.,0.])
    new,removed,fallback = mask_sky(a,np.ones_like(a,bool),np.array([[36,36],[47,36]]),flux)
    assert new[0]>0 and removed[0]>0 and not fallback[0]
    new,removed,_ = mask_sky(a,np.ones_like(a,bool),np.array([[36,36]]),flux[:1])
    assert removed[0]==new[0]==0


def test_crowded_fallback():
    theta=np.arange(8)*np.pi/4
    det=np.vstack([[36,36],36+11*np.column_stack([np.cos(theta),np.sin(theta)])])
    a=np.ones((72,72))
    new,removed,fallback=mask_sky(a,a>0,det,np.ones(len(det)))
    assert fallback[0] and new[0]==1 and removed[0]>0


def test_neighbor_counts():
    p=pd.read_csv(RES/'neighbor_pairs.csv')
    t=pd.read_csv(RES/'neighbor_windows.csv')
    r=pd.read_csv(RES/'neighbor_affected.csv')
    report=json.loads((RES/'neighbor_sky.json').read_text())
    assert len(t)==300 and len(p)==58 and groups(p)==report['pairs']
    assert len(r)==report['affected'] and r.fallback.sum()==report['fallback']
    assert sum(r.masked & ~r.ring)==report['added']
    assert sum(~r.masked & r.ring)==report['removed']
    dev=json.loads((RES/'splits.json').read_text())['dev'][:100]
    for mode,counts in report['counts'].items():
        rows=t[t['mode']==mode].sort_values('field')
        assert rows[['x','y']].values.tolist()==dev
        assert rows[list(counts)].sum().to_dict()==counts
        assert counts['both']==p[mode].sum()
        assert p.groupby('field')[mode].sum().reindex(range(100),fill_value=0).tolist()==rows.both.tolist()


def test_crossmatch_invariants():
    m=json.loads((ROOT/'datasets/manifest.json').read_text())
    assert len(m)==26 and sum(v['rows'] for v in m.values() if 'body_sha256' in v)==9386
    d=pd.read_csv(RES/'fit_counterparts.csv')
    pairs=pd.read_csv(RES/'fit_pair_coverage.csv')
    assert d.id.is_unique and len(d)==544 and (d.field<100).all()
    assert (d.cone!='outside').sum()==395
    unique=d.cosmos2020c.str.isdigit()
    assert unique.sum()==303 and (d.cosmos2020c=='ambiguous').sum()==20
    assert not d[unique].duplicated(['cone','cosmos2020c']).any()
    assert len(pairs)==58 and pairs.covered.sum()==45 and pairs.two_unique.sum()==11
    ids=set(d.id[unique])
    assert (pairs.two_unique==(pairs.id1.isin(ids)&pairs.id2.isin(ids))).all()
    assert np.allclose(np.sort(pairs.arcsec), np.sort(pd.read_csv(RES/'neighbor_pairs.csv').arcsec))
