"""Tile 099 controls, simulation layout and direct reconstruction of every call."""
import json
import numpy as np
import pandas as pd
import pytest
from src.base import RES,digest
from src.prepare099 import LOCK,check,block
from src.span_models import path,nuisance,SPEC
from src.span_stress import SUMMARY,TIMING,TABLE,signature,ARMS


def read(p):
    return json.loads(p.read_text())


def test_transfer_inputs():
    fields=read(LOCK)
    assert digest(RES/'strip099.json')==fields['archive']
    assert min(fields['cone_gaps_arcsec'].values())>5
    assert fields['max_weight_displacement_px']<.01
    t=pd.read_csv(RES/'registration099.csv')
    assert len(t)==30 and len(t[['ra','dec']].drop_duplicates())==30
    assert np.isclose(np.median(np.hypot(t.dx,t.dy)),fields['registration']['median_px'])
    assert fields['registration']['median_px']<1 and np.linalg.norm(t[['dx','dy']].median())<1
    b=read(TIMING)
    assert b['inputs']==signature() and len(b['seconds'])==10
    assert np.isclose(np.mean(b['seconds'])*600,b['projected_s'])
    assert b['projected_s']<SPEC['runtime_limit_s'] and b['free_gb']>2


def test_assignment():
    sets=read(LOCK)['sets']
    check(sets)
    assert not ({block(*v) for v in sets['observed']}&{block(*v) for v in sets['injection']})
    sets['observed'][0]=sets['injection'][0]
    with pytest.raises(ValueError):
        check(sets)


def test_profiles():
    a=np.random.default_rng(2).normal(size=(512,512)).astype('f4')
    old=a.copy()
    kernel=np.ones((3,3))/9
    layouts={}
    for arm,(count,extent) in SPEC['spans'].items():
        image,g=path(a,kernel,7,arm)
        assert np.array_equal(image,path(a,kernel,7,arm)[0])
        assert not np.array_equal(image,a)
        pts=np.array([p['points'] for p in g['truth']])
        assert len(pts)==count
        assert np.allclose(np.linalg.norm(pts[:,0]-pts[:,1],axis=1)*.03,.8)
        normal=np.array([np.cos(np.deg2rad(g['theta'])),np.sin(np.deg2rad(g['theta']))])
        assert np.isclose(np.ptp(pts.mean(axis=1)@[-normal[1],normal[0]])*.03,extent)
        layouts[arm]=pts
    assert np.array_equal(layouts['LONG'][:2],layouts['SPARSE'])
    for arm in SPEC['artifacts']:
        u=nuisance(a,7,arm)
        assert np.array_equal(u,nuisance(a,7,arm)) and np.any(u>a)
    assert not np.array_equal(nuisance(a,7,'BENT'),nuisance(a,7,'STRAIGHT'))
    assert np.array_equal(a,old)


def test_count_every_field():
    t=pd.read_csv(TABLE,float_precision='round_trip')
    report=read(SUMMARY)
    assert report['table']==digest(TABLE)
    assert report['key']==dict(benchmark=digest(TIMING),partition=digest(LOCK))
    dev=pd.read_csv(RES/'component_fit.csv',float_precision='round_trip').query("kind=='OBSERVED'")
    sets=read(LOCK)['sets']
    assert set(t.arm)==set(['OBSERVED']+ARMS)
    assert report['cutoff']==dev.full.nlargest(4).min()
    for arm,s in t.groupby('arm'):
        truth=arm in SPEC['spans']
        coords=sets['observed' if arm=='OBSERVED' else 'injection']
        assert s[['x','y']].values.tolist()==coords and s.field.tolist()==list(range(len(coords)))
        assert s.span.ge(0).all()
        high=(1+(dev.full.values[:,None]>=s.full.values[None,:]).sum(axis=0))<=.05*91
        assert np.array_equal(high,s.full>report['cutoff'])
        count=high.copy()
        if truth:
            da=abs(s.angle-s.theta)
            dr=abs(s.offset-np.where(da>=90,-s.rho,s.rho))
            hit=(np.minimum(da,180-da)<=6)&(dr<=.6)&(s.supportfull>=2)
            assert np.array_equal(s.hitfull,hit)
            assert (s.supportfull<=s.resolved).all() and (s.resolved<=SPEC['spans'][arm][0]).all()
            count&=hit.values
        else:
            assert s.hitfull.isna().all()
        left=count&(s.span.values>=1.5)
        assert report['counts'][arm]==dict(n=len(s),alerts=high.sum(),before=count.sum(),
                                           after=left.sum(),lost=count.sum()-left.sum())
    obs=t[t.arm=='OBSERVED']
    assert (obs[['bin0','bin1','bin2','bin3']].sum(axis=1)==obs.npairs).all()
    for k,v in report['agreement']['checks'].items():
        col={'A':'geometry','B':'full'}.get(k,k)
        a,b=obs[col],dev[col]
        limit=max(.2*a.mean(),2.58*np.hypot(a.sem(),b.sem()))
        assert abs(a.mean()-b.mean())<=limit and v['passed']
        assert np.allclose([a.mean(),b.mean(),limit],[v['observed'],v['development'],v['limit']])


def test_observed_review():
    from src.span_review import REVIEW,group_ids
    t=pd.read_csv(TABLE)
    s=t[(t.arm=='OBSERVED')&(t.full>read(SUMMARY)['cutoff'])]
    r=pd.read_csv(REVIEW)
    assert np.array_equal(r.field,s.field)
    assert np.array_equal(r.retained,s.span>=1.5)
    assert np.array_equal(r.selected,s.selected)
    assert (r.same_region<=r.selected).all()
    assert (r.largest_region_endpoints+r.unidentified<=2*r.selected).all()
    seg=np.zeros((15,15),int)
    seg[6,6]=2
    assert group_ids(seg,[(6,6),(7.8,6),(8.2,6)]).tolist()==[2,2,0]


def test_short_retention_audit():
    t=pd.read_csv(TABLE)
    s=t[(t.arm=='SHORT')&t.hitfull.eq(True)&(t.full>read(SUMMARY)['cutoff'])&(t.span>=1.5)]
    r=pd.read_csv(RES/'span_short099.csv')
    assert np.array_equal(r.field,s.field)
    assert np.array_equal(r.matched,s.supportfull)
    assert np.array_equal(r.selected,s.selected)
    assert np.allclose(r.span,s.span)
    assert (r.matched_span<1.5).all()
