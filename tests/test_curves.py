import json
import numpy as np
import pandas as pd
from src.review_curves import RES,contributions,rank_arrays,curves


def test_ties_and_vertical_segments():
    h,t=rank_arrays(np.array([5,4,3,2,1]),np.array([[4,4,2]]))
    at,area=contributions(h,t,1)
    np.testing.assert_allclose(at,[[1,.5,0,0,0]])
    np.testing.assert_allclose(area,[[1,.25,0,0,0]])
    assert contributions(h,t,2)[0][0,2]==1


def test_integral_against_independent_trapezoids():
    metrics=json.loads((RES/'review_curves.json').read_text())['metrics']
    t=pd.read_csv(RES/'trials.csv',float_precision='round_trip')
    c=pd.read_csv(RES/'controls.csv',float_precision='round_trip').query("kind=='OBSERVED'")
    saved=pd.read_csv(RES/'review_curves.csv',float_precision='round_trip')
    pd.testing.assert_frame_equal(curves(t,c),saved)
    for m in 'AB':
        sub=saved[(saved.method==m)&(saved.alarm<=.05)]
        assert sub.alarm.iloc[-1]==.05
        for column,name in [('localized','path'),('positive','score')]:
            assert np.isclose(np.trapezoid(sub[column],sub.alarm)/.05,
                              metrics[name+'_mean0to5_'+m]['estimate'])
            assert sub[column].iloc[-1]==metrics[name+'_at5_'+m]['estimate']
        assert saved[saved.method==m].localized.iloc[-1]==t['hit'+m].mean()


def test_geometry_bounds():
    # Worst-case norm of any truth center relative to (256,256).
    assert 255-np.hypot(168+16,25+.98*3.2/.03)>29
    t=pd.read_csv(RES/'trials.csv')
    faint=t[t.level==100]
    assert ((faint.resolved>=2).sum(),(faint.supportB>=2).sum(),faint.hitB.sum(),
            faint.recoverB.sum())==(69,4,1,0)


def test_catalog_shift_accounting():
    c=json.loads((RES/'review_offsets.json').read_text())['cones']
    assert sum(r['n'] for r in c.values())==319
    assert sum(r['original_unique'] for r in c.values())==245
    assert sum(sum(r['shifted_unique']) for r in c.values())==133
    assert sum(sum(i for i,n in r['quadrants'].values()) for r in c.values())==303
    assert sum(sum(n for i,n in r['quadrants'].values()) for r in c.values())==395
    for r in c.values():
        assert len(r['shifted_unique'])==12 and max(r['shifted_unique'])<=r['n']
        assert all(0<=i<=n for i,n in r['flag1_total'].values())


def test_development_wide():
    from src.base import ROOT,digest
    bench=json.loads((RES/'wide_benchmark.json').read_text())
    assert len(bench['times'])==10 and bench['estimated_seconds']<900
    for p,h in bench['hashes'].items():
        if p in ('data/processed/mask.fits','data/raw/066.fits') and not (ROOT/p).exists():
            continue
        assert digest(ROOT/p)==h
    t=pd.read_csv(RES/'review_wide.csv')
    assert t[['x','y']].values.tolist()==json.loads((RES/'splits.json').read_text())['dev'][:100]
    assert t.kind.eq('SIMULATED').all() and t.seed.is_unique and t.margin.min()>38
    assert t.level.value_counts().to_dict()=={300:50,900:50}
    for name in ['pilot','reverse','candidate']:
        for m in 'AB':
            a=t.filter(like=name+'_'+m+'_').copy()
            a.columns=[k.split('_')[-1] for k in a.columns]
            assert a.hit.equals((a.angle<=6)&(a.offset<=.6)&(a.support>=2))
    np.testing.assert_allclose(t.pilot_B_score,t.reverse_B_score,rtol=0,atol=1e-12)
    assert (t.pilot_B_hit!=t.reverse_B_hit).sum()==30
    assert (t.pilot_B_hit.sum(),t.reverse_B_hit.sum(),t.candidate_B_hit.sum())==(56,32,62)
