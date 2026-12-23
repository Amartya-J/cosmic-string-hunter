"""Spatially cross-fitted development scores. No 089 inputs."""
import json
import numpy as np
import pandas as pd
from scipy.stats import theilslopes
from .base import RES,save,digest
from .crowding066 import SPEC,TABLE

METHODS=['raw','adjusted','similarity']


def fold(t,k):
    ref=t[(t.fold!=k)&(t.condition=='OBSERVED')]
    val=t[t.fold==k].copy()
    if set(ref.field)&set(val.field) or len(ref)<20 or not ref.field.is_unique:
        raise ValueError('fold leakage or undersized calibration')
    fit=theilslopes(np.log1p(ref.geometry),np.log1p(ref.npairs),method='joint')
    def adjust(a):
        return np.log1p(a.geometry)-fit.intercept-fit.slope*np.log1p(a.npairs)
    info=dict(fold=int(k),train=len(ref),evaluate=len(val)//3,slope=fit.slope,
              intercept=fit.intercept)
    for name,col in zip(METHODS,['geometry','geometry','full']):
        controls=(adjust(ref) if name=='adjusted' else ref[col]).values
        new=(adjust(val) if name=='adjusted' else val[col]).values
        p=(1+(controls[:,None]>=new).sum(0))/(1+len(controls))
        call=p<=.05
        val[name+'_tail']=p
        val[name+'_alert']=call
        val[name+'_spread']=call&(val[col+'_span']>=1.5)
        info[name+'_cutoff']=np.sort(controls)[-((len(controls)+1)//20)]
    return val,info


def evaluate(t):
    if len(t)!=270 or t.duplicated(['field','condition']).any() or not all(
            set(g.condition)==set(SPEC['conditions']) and g.fold.nunique()==1
            for _,g in t.groupby('field')):
        raise ValueError('unpaired')
    groups,info=zip(*(fold(t,k) for k in range(5)))
    o=pd.concat(groups).sort_index()
    v=o[o.condition=='OBSERVED']
    paths=o[o.condition=='SIMULATED_PATH']
    trails=o[o.condition=='SIMULATED_TRAIL']
    counts={}
    for name in METHODS:
        hit=paths.hitfull.eq(True) if name=='similarity' else paths.hitgeometry.eq(True)
        counts[name]={}
        for stage in ['alert','spread']:
            col=name+'_'+stage
            a=v.set_index('field')[col]
            b=trails.set_index('field')[col]
            counts[name][stage]=dict(observed=int(a.sum()),trail=int(b.sum()),
                new_on_trail=int((~a&b).sum()),lost_on_trail=int((a&~b).sum()),
                smooth=int(trails[trails.modulated.eq(False)][col].sum()),
                modulated=int(trails[trails.modulated.eq(True)][col].sum()),
                path_alert=int(paths[col].sum()),localized=int(hit.sum()),
                recovered=int((paths[col]&hit).sum()))
    return o,dict(scope='Exploratory five-fold spatial comparison on 90 development backgrounds. '
                  'Each condition shares the same windows. A trail is a synthetic negative stress test. '
                  'The spread check is a post-filter without recalibration.',
                  folds=list(info),counts=counts)


if __name__=='__main__':
    t=pd.read_csv(TABLE,float_precision='round_trip')
    rows,summary=evaluate(t)
    keys=['field','fold','condition']+[k+'_'+v for k in METHODS for v in ['tail','alert','spread']]
    rows[keys].to_csv(RES/'crowding_calls.csv',index=False)
    save(RES/'crowding_report.json',dict(source=digest(TABLE),**summary))
    print(json.dumps(summary['counts'],indent=2))
