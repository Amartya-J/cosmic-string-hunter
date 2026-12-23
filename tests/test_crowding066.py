import json
import numpy as np
import pandas as pd
import pytest
from src.base import digest,ROOT,RES
from src.crowding066 import BENCH,TABLE,spread,trail
from src.crowding_report import evaluate,fold,METHODS


def test_trail_is_additive():
    a=np.random.default_rng(7).normal(size=(512,512)).astype('f4')
    orig=a.copy()
    b,meta=trail(a,5,False)
    assert meta['modulated'] and not trail(a,6,False)[1]['modulated']
    assert np.array_equal(orig,a) and np.array_equal(b,trail(a,5,False)[0])
    assert np.all(b>=a) and np.max(b-a)>10
    assert not np.array_equal(b,trail(a,5,True)[0])


def test_tangential_spread():
    rows=[dict(mx=5*i,my=0.,weight=1.) for i in range(6)]
    assert spread(rows,range(6),0,'geometry')==0
    assert spread(rows,range(6),90,'geometry')==25
    rows[0]['weight']=.001
    assert spread(rows,range(6),90,'full')==20
    assert spread(rows,[],45,'full')==0


def test_photometric_reference():
    b=json.loads(BENCH.read_text())
    assert len(b['seconds'])==10 and b['projected_s']<900
    assert all(digest(ROOT/p)==h for p,h in b['files'].items())
    t=pd.read_csv(TABLE,float_precision='round_trip')
    ref=pd.read_csv(RES/'component_fit.csv',float_precision='round_trip')
    assert t.groupby('field')[['x','y','fold']].nunique().eq(1).all().all()
    assert t.condition.value_counts().tolist()==[90,90,90]
    for key,kind in [('SIMULATED_PATH','SIMULATED'),('OBSERVED','OBSERVED')]:
        g=t[t.condition==key]
        s=ref[ref.kind==kind]
        for col in ['field','x','y','sources','npairs','full','geometry','full_rho','full_theta']:
            np.testing.assert_allclose(g[col],s[col],atol=1e-12,rtol=0)
    assert t.query("condition=='SIMULATED_TRAIL'").modulated.sum()==45


def test_folds_do_not_fit_held_out_labels():
    t=pd.read_csv(TABLE,float_precision='round_trip')
    assert set(t.fold)==set(range(5))
    for i in range(5):
        a,original=fold(t,i)
        shifted=t.copy()
        shifted.loc[(t.fold==i)|(t.condition!='OBSERVED'),'geometry']+=2500
        _,changed=fold(shifted,i)
        assert original==changed
        assert all(a[m+'_tail'].between(0,1).all() for m in METHODS)
    with pytest.raises(ValueError):
        evaluate(t.iloc[:-1])


def test_complete_replay():
    t=pd.read_csv(TABLE,float_precision='round_trip')
    o,r=evaluate(t)
    saved=pd.read_csv(RES/'crowding_calls.csv',float_precision='round_trip')
    pd.testing.assert_frame_equal(o[saved.columns],saved)
    for m in METHODS:
        assert not (o[m+'_spread']&~o[m+'_alert']).any()
    assert dict(source=digest(TABLE),**r)==json.loads((RES/'crowding_report.json').read_text())
