"""Offline row-by-row audit of held-out outputs, including the assignment of ties."""
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from src.base import ROOT,RES,digest
from src.components import schedule,NAMES
from src.prepare089 import LOCK
from src.transfer089 import INPUTS,CONTROL,TIMING,TRIALS,provenance
from src.component_report import FIT,summarize


def table(path):
    return pd.read_csv(path,float_precision='round_trip')


def test_provenance():
    assert json.loads(TIMING.read_text())['files']==provenance()
    l=json.loads(LOCK.read_text())
    r=table(RES/'registration089.csv')
    assert len(r)==30 and np.isclose(np.median(np.hypot(r.dx,r.dy)),l['registration']['median_px'])
    assert l['registration']['pass'] and l['registration']['median_px']<1
    assert len(set(zip(r.ra,r.dec)))==30
    m=json.loads((RES/'strip089.json').read_text())
    for k in ['sci','wht']:
        f=m['files'][k]
        assert len(f['sha256'])==64 and set(f['parts'])=={f'{k}{i:03}.bin' for i in range(len(f['parts']))}
        assert len(f['parts'])*m['step']<2e9


def test_control_cutoffs():
    t=table(INPUTS)
    sets=json.loads(LOCK.read_text())['sets']
    report=json.loads(CONTROL.read_text())
    assert not t.duplicated(['x','y']).any()
    assert t[['bin0','bin1','bin2','bin3']].sum(axis=1).equals(t.npairs)
    for name in ['calibration','audit']:
        v=t[t.role==name]
        assert v[['x','y']].values.tolist()==sets[name]
        assert v.kind.eq('OBSERVED' if name=='audit' else 'SIMULATED').all()
        assert v.usable.min()>=.98*512**2
    a=t[t.role=='calibration']
    b=t[t.role=='audit']
    calls=[]
    for k in ('geometry','full'):
        above=a[k].values[:,None]>=b[k].values[None,:]
        mask=(1+above.sum(axis=0))*20<=len(a)+1
        assert np.array_equal(mask,b[k].values>report[k]['strict_cutoff'])
        assert mask.sum()==report[k]['alarms']
        assert np.allclose(binomtest(mask.sum(),len(b)).proportion_ci(),report[k]['ci95'])
        calls.append(mask)
    assert sum(calls[0]&~calls[1])==report['difference']['A_only']
    assert sum(calls[1]&~calls[0])==report['difference']['B_only']
    assert not report['equivalent']


def verify_localization(s,names):
    for k in names:
        da=(s[k+'_theta']-s.theta).abs()
        dr=(s[k+'_rho']-s.rho*np.where(da<90,1,-1)).abs()
        assert (s['support'+k]<=s.resolved).all()
        hits=(np.minimum(da,180-da)<=6)&(dr<=.6)&(s['support'+k]>=2)
        assert np.array_equal(hits,s['hit'+k])


def test_development():
    t=table(FIT)
    obs=t.query("kind=='OBSERVED'").reset_index(drop=True)
    sim=t.query("kind=='SIMULATED'")
    assert sim[['x','y']].values.tolist()==json.loads((RES/'splits.json').read_text())['dev'][:90]
    assert sim[['split','level']].values.tolist()==[list(c) for c in schedule(90,1)]
    verify_localization(sim,NAMES)
    old=table(RES/'review_order.csv').query("version=='candidate' and field<90")
    for k,m in [('geometry','A'),('full','B')]:
        ref=old[old.method==m]
        assert np.allclose(obs[k],ref.score,atol=1e-12,rtol=0)
        assert np.allclose(obs[k+'_theta'],ref.theta)
        assert np.allclose(obs[k+'_rho'],ref.rho)


def test_stopping_rule():
    record=json.loads(CONTROL.read_text())
    assert TRIALS.exists()==record['agreement']['passed']
    if not TRIALS.exists():
        return
    s=table(TRIALS)
    assert s.kind.eq('SIMULATED').all()
    assert s[['x','y']].values.tolist()==json.loads(LOCK.read_text())['sets']['injection']
    assert s[['split','level']].values.tolist()==[list(c) for c in schedule(len(s),41)]
    verify_localization(s,['geometry','full'])
    for k in ('geometry','full'):
        alarm=s[k]>record[k]['strict_cutoff']
        assert (alarm&s['hit'+k]).equals(s['recover'+k])


def test_replay_summary():
    assert json.loads(json.dumps(summarize(),default=lambda a:a.tolist()))==json.loads(
        (RES/'component_report.json').read_text())


def test_alarm_attribution():
    from src.inspect089 import flagged
    from src.transfer_sensitivity import run
    alerts=flagged()
    pairs=table(RES/'alert_pairs089.csv')
    for (field,k),g in pairs.groupby(['field','method']):
        r=alerts.loc[alerts.field==field].iloc[0]
        assert r[k+'_alarm']
        assert np.isclose(g.contribution.sum(),r[k])
        assert len(set(g.i)|set(g.j))==2*len(g)
    assert len(pairs.groupby(['field','method']))==9
    assert set(alerts[alerts.geometry_alarm].pair_rank)==set(range(1,7))
    assert json.loads(json.dumps(run(),default=lambda a:a.tolist()))==json.loads(
        (RES/'sensitivity089.json').read_text())
    ridge=json.loads((RES/'ridge089.json').read_text())
    p=pairs[pairs.field==168]
    assert len(p)==10
    d=[abs(p['y'+j]-ridge['slope']*p['x'+j]-ridge['intercept'])/np.hypot(1,ridge['slope'])
       for j in '12']
    assert np.isclose(np.max(d),ridge['max_distance_px']) and np.max(d)<1.02


def test_replay_upper_bound():
    from src.replay_components import ceiling,optimum
    from src.components import best,grid
    from src.search_candidate import disjoint
    r=np.random.default_rng(420)
    for n in [4,6,8]:
        edges=[dict(i=i,j=j,mx=r.normal(),my=r.normal(),phi=0.,sep=3.,weight=r.uniform())
               for i in range(n) for j in range(i+1,n)]
        bins=grid(edges)
        for mode in ['A','B']:
            for subset in list(bins)[:8]:
                assert ceiling(edges,subset,mode=='A')>=disjoint(edges,subset,mode)[1]
            assert optimum(edges,bins,mode=='A')==best(edges,bins,mode)


def test_geometry_feasibility():
    trial=table(TRIALS)
    cut=json.loads(CONTROL.read_text())['geometry']['strict_cutoff']
    eligible=trial.sources>=2*(cut+1)
    assert (~eligible).sum()==126
    assert (~eligible&trial.hitgeometry).sum()==55
    assert not trial.loc[~eligible,'alarmgeometry'].any()
    assert ((trial.supportfull>=5)&trial.recoverfull).sum()==70
    assert (trial.full_tied_bins>1).sum()==128
