"""Descriptive only. No control or trial is removed and no new threshold is deployed."""
import numpy as np
import pandas as pd
from .transfer089 import INPUTS,TRIALS,SPEC
from .base import RES,save
from .inspect089 import flagged


def run():
    t=pd.read_csv(INPUTS,float_precision='round_trip')
    m=t.query("role=='calibration'")
    v=t.query("role=='audit'")
    f=flagged()
    r=int((len(m)+1)*SPEC['target'])
    draws=np.random.default_rng(890225).integers(0,len(m),(10000,len(m)))
    out={}
    counts=[]
    for name in SPEC['objectives']:
        cuts=np.partition(m[name].values[draws],-r,axis=1)[:,-r]
        alarms=(v[name].values[:,None]>cuts).sum(0)
        counts.append(alarms)
        out[name]=dict(cutoffs=np.quantile(cuts,[.025,.975]),alarms=np.quantile(alarms,[.025,.975]),
                       ranks=f.loc[f[name+'_alarm'],'pair_rank'].values)
    out.update(seed=890225,draws=10000,alarm_difference=np.quantile(counts[1]-counts[0],[.025,.975]),
               scope='Resample calibration windows jointly with replacement, hold observed sky fixed. '
                     'Percentile ranges omit spatial dependence and new-sky uncertainty. Column and rank '
                     'diagnostics selected after observing alarms. No exclusion.',
               p95pairs=t.groupby('role').npairs.quantile(.95).to_dict(),
               high_x=dict(minimum_x=int(f.x.min()),eligible=int(sum(v.x>=f.x.min())),
                           alarms=len(f),all_windows=len(v)))
    return out


if __name__=='__main__':
    save(RES/'sensitivity089.json',run())
