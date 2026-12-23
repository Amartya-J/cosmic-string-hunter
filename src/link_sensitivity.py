"""Descriptive paired block resampling with cutoff recalibration on each draw."""
import numpy as np
import pandas as pd
from .base import RES,digest,rng,save
from .link_report import CALLS,FIELDS,KEYS

OUTPUT=RES/'link_sensitivity066.json'


def draw_counts(f,draws):
    gen=rng(661502)
    counts=np.zeros((draws,len(f)),dtype=int)
    blocks=[]
    for fold,t in f.groupby('fold'):
        # Keep neighboring anchors together, clipping each block to its fold.
        ids=t.groupby([t.x//1088,t.y//3136]).ngroup().values
        n=ids.max()+1
        blocks.append(int(n))
        mult=gen.multinomial(n,np.full(n,1/n),size=draws)
        counts[:,t.field.values]=mult[:,ids]
    return counts,blocks


def rates(f,t,mult):
    result={}
    for k in KEYS:
        scores=t[t.method==k].pivot(index='field',columns='arm',values='score')
        hits=t[t.method==k].pivot(index='field',columns='arm',values='localized')
        ref=scores.ORIGINAL.values
        flags=np.zeros(mult.shape,dtype=float)
        for fold in sorted(f.fold.unique()):
            test=f.fold.values==fold
            order=np.flatnonzero(~test)
            order=order[np.argsort(-ref[order])]
            cdf=mult[:,order].cumsum(axis=1)
            rank=(1+cdf[:,-1])//20
            if rank.min()<1:
                raise ValueError('too few resampled controls')
            pick=(cdf>=rank[:,None]).argmax(axis=1)
            flags[:,test]=ref[order[pick],None]
        for arm in ['ORIGINAL','ROTATED','ALIGNED','OUTER_ONLY']:
            event=scores[arm].values[None,:]>flags
            if arm in ('ALIGNED','OUTER_ONLY'):
                event&=hits[arm].values[None,:]
            result[k,arm]=(mult*event).sum(axis=1)/mult.sum(axis=1)
    return result


def main():
    f=pd.read_csv(FIELDS)
    t=pd.read_csv(CALLS,float_precision='round_trip')
    mult,blocks=draw_counts(f,4000)
    v=rates(f,t,np.vstack([np.ones((1,len(f)),int),mult]))
    report={}
    for arm in ['ORIGINAL','ROTATED','ALIGNED','OUTER_ONLY']:
        delta=v['ends',arm]-v['sum',arm]
        report[arm]=dict(ends_minus_sum=float(delta[0]),p025_p975=np.quantile(delta[1:],[.025,.975]))
    save(OUTPUT,dict(draws=4000,block_counts=blocks,calls=digest(CALLS),results=report))
    print(report)


if __name__=='__main__':
    main()
