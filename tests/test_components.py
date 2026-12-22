import json
import numpy as np
import pytest
from src import components as comp
from src import search_candidate
from src.prepare089 import check,LOCK
from src.base import RES,digest,ROOT


def edge(i,j,gen):
    c=gen.uniform(-1,1)
    r=gen.uniform(.1,1.)
    s=gen.uniform(0,5)
    a=gen.uniform(0,90)
    rms=gen.uniform(.1,5)
    faint=bool(gen.integers(2))
    w=(max(0,c)*np.sqrt(r)*np.exp(-s/3-np.deg2rad(a)/4)
       /(1+max(0,rms-1)/4)*(.25 if faint else 1))
    return dict(i=i,j=j,phi=gen.uniform(0,.075),mx=gen.uniform(-.3,.3),my=gen.uniform(-1,1),
                sep=gen.uniform(.2,3),corr=c,ratio=r,size_diff_px=s,angle_diff_deg=a,
                residual_sigma=rms,unresolved=faint,weight=w)


def test_weights_are_individual_omissions():
    p=dict(corr=.8,ratio=.81,size_diff_px=1.5,angle_diff_deg=np.rad2deg(.8),
           residual_sigma=5,unresolved=True,weight=.8*.9*np.exp(-.7)/8)
    f=comp.factors(p)
    assert list(f)==comp.NAMES
    assert f['geometry']==1 and f['corr_only']==.8
    for k,r in zip(comp.NAMES[2:-1],[.8,.9,np.exp(-.5),np.exp(-.2),.5,.25]):
        assert np.isclose(f[k]*r,p['weight'])
    p.update(corr=-.5,weight=0.)
    assert {k for k,v in comp.factors(p).items() if v>0}=={'geometry','no_corr'}


def test_reuse_matches_original_solver():
    gen=np.random.default_rng(192)
    for n in [0,3,5,7]:
        edges=[edge(i,j,gen) for i in range(n) for j in range(i+1,n)]
        scores=comp.compare(edges,comp.NAMES)
        for name,p in scores.items():
            table=edges if name=='geometry' else [
                dict(e,weight=comp.factors(e)[name]) for e in edges]
            ref=search_candidate.search(table)['A' if name=='geometry' else 'B']
            assert all(ref[k]==v for k,v in p.items())
            ids=[edges[i][k] for i in p['indices'] for k in ('i','j')]
            assert len(ids)==len(set(ids))


def test_schedule_split_guards():
    fields=json.loads(LOCK.read_text())
    assert digest(RES/'strip089.json')==fields['archive']
    check(fields['sets'])
    assert fields['registration']['median_px']<1 and fields['max_weight_displacement_px']<=.01
    assert min(fields['cone_gaps_arcsec'].values())>5
    for n,branch in [(90,1),(len(fields['sets']['injection']),41)]:
        a=comp.schedule(n,branch)
        assert a==comp.schedule(n,branch)
        assert all(len(set(a[i:i+15]))==15 for i in range(0,n,15))
    fields['sets']['audit'][0]=fields['sets']['calibration'][0]
    with pytest.raises(ValueError):
        check(fields['sets'])


def test_fingerprints():
    b=json.loads(comp.BENCH.read_text())
    assert b['code']==comp.fingerprint() and len(b['seconds'])==10
    assert b['projected_s']<1200
    for f,h in b['code'].items():
        assert digest(ROOT/f)==h


def test_unachievable_margin_and_design():
    from src.plan_alarms import cp
    from src.review_statistics import paired
    from scipy.stats import binomtest
    a=json.loads((RES/'alarm_design.json').read_text())
    t=np.zeros(180,dtype=bool)
    low,high=paired(t,t)['ci95']
    assert np.isclose(high,-low) and high>.02
    assert np.isclose(high,a['zero_discordance_bound_at_180'])
    for j in [0,1,4,90,179,180]:
        assert np.allclose(cp(j,180,.025),binomtest(j,180).proportion_ci(.975))
    assert all(r['both_conditions']<=r['interval_pass'] for r in a['grid'])
    assert all(r['interval_pass']==0 for r in a['grid'] if r['n']==180)
