import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from src.validate_field import V,RES,check_lock,summarize,interval,cKDTree
from src.validation_archive import IMAGE,RAWDIR
from src.base import digest
def read(name):
    return json.loads((RES/name).read_text())
def test_freeze_and_coverage():
    check_lock()
    s=read('validation_069.json')
    assert s['cone_gap_arcsec']>900
    t=pd.read_csv(RES/'validation_069.csv',dtype={'tile':str})
    assert set(t.tile)=={'069'} and set(t.kind)=={'OBSERVED'}
    z=t.drop_duplicates('field')
    assert len(z)==s['fields']==200 and len(t)==600
    assert t.groupby('field').method.nunique().eq(3).all()
    assert not cKDTree(z[['x','y']]).query_pairs(543,p=np.inf)
    assert z.area_arcmin2.min()>=.98*512**2*.03**2/3600
    assert np.isclose(z.area_arcmin2.sum(),s['area_arcmin2'])
    assert summarize(t)==s['counts'] and interval(t)==s['paired']
    assert not any(c['gate_pass'] for c in s['counts'].values())
def test_astrometry_and_pairs():
    r=pd.read_csv(RES/'registration_069.csv')
    p=pd.read_csv(RES/'pairs_069.csv')
    assert len(r)==30 and np.allclose(r.offset,np.hypot(r.dx,r.dy))
    assert r.offset.median()<1 and len(r[r.offset>=1])==2
    assert not set(r[r.offset>=1].id)&(set(p.id1)|set(p.id2))
    assert len(p)==89 and np.allclose(np.hypot(p.x1-p.x2,p.y1-p.y2)*.03,p.sep_arcsec)
    assert p.sep_arcsec.between(.2,1.6).all()
    for method,t in pd.read_csv(RES/'validation_069.csv').groupby('method'):
        for k,c in [(0,'missing'),(1,'one'),(2,'both')]:
            assert (p[method]==k).sum()==t[c].sum()
    assert ((p.Peaks==2)&(p.Filtered==2)).sum()==48
def test_cached_positions():
    t=pd.read_csv(RES/'validation_069.csv')
    p=pd.read_parquet(V/'positions.parquet')
    assert np.isfinite(p[['ra','dec','x','y']]).all().all()
    assert p.groupby(['field','method']).size().to_dict()==t.set_index(['field','method']).detections.to_dict()
def test_integrity():
    if not IMAGE.exists():pytest.skip('full 069 strip required')
    m=read('archive_069.json')
    for k,v in m['sha256'].items():
        if k=='catalog.tbl':continue
        assert digest(IMAGE if k=='strip.fits' else RAWDIR/k)==v
