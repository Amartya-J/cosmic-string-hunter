"""Recompute paired intervals for the fixed-denominator 066 development comparison."""
import json
import numpy as np
import pandas as pd
from .base import RES, ROOT, digest, rng, save
from .selection import CONFIG, LOCK, SPEC, choose, summary


def intervals(t, blocks=False):
    cols = ['matched','selected','detections','both','close']
    counts = t[cols + ['base_'+c for c in cols]]
    if blocks:
        counts = counts.groupby([(t.x-64)//2176,(t.y-64)//2176]).sum()
    a = counts.to_numpy()
    sample = rng(SPEC['seed_stream'],500+int(blocks)).integers(
        0,len(a),(SPEC['bootstrap_draws'],len(a)))
    sums = np.vstack([a.sum(0),a[sample].sum(1)])

    def metrics(data):
        m,n,d,b,p = data.T
        return dict(recall=m/n,fraction=m/d,both=b/p,f1=2*m/(n+d))

    new,old = metrics(sums[:,:5]),metrics(sums[:,5:])
    result = dict(groups=len(a))
    for key in new:
        values = new[key]-old[key]
        result[key] = dict(delta=float(values[0]),ci95=np.quantile(values[1:],[.025,.975]).tolist())
    return result


def audit(t):
    lock = json.loads(LOCK.read_text())
    if (digest(ROOT/'src/selection.py') != lock['code'] or digest(CONFIG) != lock['config']
            or digest(RES/'splits.json') != lock['splits']):
        raise ValueError('lock mismatch')
    grid = pd.read_csv(RES/'selection_grid.csv',float_precision='round_trip')
    best = choose(grid.to_dict('records'))
    for k,v in lock['rule'].items():
        if v != best['fraction_cut' if k == 'fraction' else k]:
            raise ValueError('fit mismatch')
    if (t.field.tolist() != list(range(100,293)) or not t.selected.equals(t.base_selected)
            or not t.close.equals(t.base_close) or (t.x+512 > 6700).any()
            or not (t.role.eq('dev') & t.kind.eq('OBSERVED')).all()):
        raise ValueError('changed partition or denominator')
    old = pd.read_csv(RES/'filter_study.csv').query("stage=='check' and method=='Photutils' and cut==2")
    cols = ['field','x','y']
    for name in ('selected','detections','close','both','matched','unmatched'):
        if not np.array_equal(old[cols+[name]].values,t[cols+['base_'+name]].values):
            raise ValueError('baseline drift')
    if (t.retained > t[['both','base_both']].min(axis=1)).any():
        raise ValueError('invalid paired count')
    s = summary(t)
    return dict(fixed_pass=min(s['recall'],s['fraction'])>=.8,
                lost_pairs=int(t.base_both.sum()-t.retained.sum()),
                gained_pairs=int(t.both.sum()-t.retained.sum()),
                windows=intervals(t),blocks=intervals(t,True))


if __name__=='__main__':
    save(RES/'selection_intervals.json',audit(pd.read_csv(RES/'selection_check.csv')))
