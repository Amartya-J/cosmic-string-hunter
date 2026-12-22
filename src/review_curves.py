"""Post-hoc ROC diagnostics on saved pilot scores. Never exports settings for a scan."""
import json
import numpy as np
import pandas as pd
from .base import RES,save,digest

SEED=661222
DRAWS=10000
LIMIT=.05


def contributions(higher,ties,budget):
    """Expected acceptance and its mean over [0,budget], in control-count units.

    Choose a uniformly randomized fraction of the tied group. At a vertical
    step use its upper endpoint (accept positives above the next control).
    """
    room=np.maximum(budget-higher,0.)
    frac=np.where(ties>0,np.minimum(room/np.maximum(1,ties),1.),higher<=budget)
    area=frac*(room-.5*ties*frac)/budget
    return frac,area


def rank_arrays(pos,neg):
    """For each positive, count controls with strictly greater and equal scores."""
    ordered=np.sort(neg,axis=1)
    left=np.stack([np.searchsorted(row,pos,'left') for row in ordered])
    right=np.stack([np.searchsorted(row,pos,'right') for row in ordered])
    return neg.shape[1]-right,right-left


def estimate(t,c,groups,draws,controls):
    # Every bootstrap copy of a test window carries its entire injection history.
    counts=draws[:,groups]
    totals=counts.sum(1)
    out={}
    for m in 'AB':
        higher,ties=rank_arrays(t[m].to_numpy(),c[m].to_numpy()[controls])
        at,mean=contributions(higher,ties,LIMIT*len(c))
        for name,w in [('score',counts),('path',counts*t['hit'+m].to_numpy())]:
            out[name+'_at5_'+m]=(w*at).sum(1)/totals
            out[name+'_mean0to5_'+m]=(w*mean).sum(1)/totals
    for key in list(out):
        if key.endswith('_B'):
            out[key[:-1]+'delta']=out[key]-out[key[:-1]+'A']
    return pd.DataFrame(out)


def curves(t,c):
    curves=[]
    for m in 'AB':
        frame=pd.DataFrame(dict(value=np.r_[t[m],c[m]],
                                alarm=np.r_[np.zeros(len(t)),np.ones(len(c))],
                                positive=np.r_[np.ones(len(t)),np.zeros(len(c))],
                                localized=np.r_[t['hit'+m],np.zeros(len(c))]))
        step=frame.groupby('value').sum().sort_index(ascending=False).cumsum()
        rates=step.div([len(c),len(t),len(t)])
        # Order of rows corresponds to accepting each new tied group in full.
        rates.loc[np.inf]=0.
        curves.append(rates.sort_index(ascending=False).assign(method=m).reset_index())
    return pd.concat(curves,ignore_index=True)


def audit():
    inputs=json.loads((RES/'review_statistics.json').read_text())['inputs']
    if any(digest(RES/p)!=h for p,h in inputs.items()):
        raise ValueError('pilot inputs changed')
    t=pd.read_csv(RES/'trials.csv',float_precision='round_trip')
    c=pd.read_csv(RES/'controls.csv',float_precision='round_trip').query("kind=='OBSERVED'")
    groups=t.groupby(['x','y'],sort=True).ngroup().to_numpy()
    n=groups.max()+1
    if (len(c),len(t),n)!=(80,750,279):
        raise ValueError('sample drift')
    point=estimate(t,c,groups,np.ones((1,n),int),np.arange(len(c))[None,:])
    r=np.random.default_rng(SEED)
    samples=[]
    for _ in range(DRAWS//100):
        draws=r.multinomial(n,np.full(n,1/n),size=100)
        controls=r.integers(0,len(c),size=(100,len(c)))
        samples.append(estimate(t,c,groups,draws,controls))
    b=pd.concat(samples,ignore_index=True)
    results={k:dict(estimate=float(point[k].iloc[0]),
                    percentile95=b[k].quantile([.025,.975]).tolist()) for k in b}
    return curves(t,c),dict(run='b939bfd127ee',inputs=inputs,draws=len(b),seed=SEED,limit=LIMIT,
        note='Exploratory only. Jointly resample A/B on 279 test windows and independently '
             'on 80 observed controls. Rates include all 750 trials. Score counts any alert, '
             'path also requires frozen localization. Mean is raw partial area divided by 0.05. '
             'Delta is B minus A. Marginal percentile ranges omit cross-window dependence, '
             'pipeline selection and new-field variation. No settings chosen for future use.',
        metrics=results)


if __name__=='__main__':
    table,summary=audit()
    table.to_csv(RES/'review_curves.csv',index=False)
    save(RES/'review_curves.json',summary)
