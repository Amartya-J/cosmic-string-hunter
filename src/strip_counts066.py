"""Count selected ACS centers in random finite rectangles, with no lensing simulation."""
import json
import numpy as np
import pandas as pd
from .base import OUT,RES,C,rng,save,digest

N=100
HALF_LENGTH=5.04
OUTFILE=RES/'strip_counts066.csv'


def counts(xy,theta,offset,widths):
    normal=np.stack([np.cos(theta),np.sin(theta)],axis=1)
    tangent=np.stack([-np.sin(theta),np.cos(theta)],axis=1)
    near=abs(normal@xy.T-offset[:,None])
    along=abs(tangent@xy.T)<=HALF_LENGTH
    return np.stack([(along&(near<=w/2)).sum(axis=1) for w in widths])


def main():
    lock=json.loads((RES/'selection_lock.json').read_text())
    if (digest(OUT/'clean.parquet')!=lock['inputs']['clean.parquet']
            or digest(RES/'splits.json')!=lock['splits']):
        raise ValueError('catalog or split drift')
    dev=json.loads((RES/'splits.json').read_text())['dev']
    t=pd.read_parquet(OUT/'clean.parquet')
    coords=t[['x','y']].values
    widths=C['splittings']
    rows=[]
    for field,(x,y) in enumerate(dev):
        local=coords-[x+256,y+256]
        xy=local[(abs(local)<256).all(axis=1)]*C['scale']
        g=rng(661301,field)
        theta=g.uniform(0,np.pi,N)
        offset=g.uniform(-.75,.75,N)
        for w,values in zip(widths,counts(xy,theta,offset,widths)):
            rows.append(dict(field=field,width=w,centers=len(xy),total=int(values.sum()),
                             zero=int((values==0).sum()),one=int((values==1).sum()),
                             two_plus=int((values>=2).sum()),six_plus=int((values>=6).sum()),
                             maximum=int(values.max())))
    out=pd.DataFrame(rows)
    out.to_csv(OUTFILE,index=False)
    agg=out.groupby('width')[['total','zero','one','two_plus','six_plus']].sum()
    agg['maximum']=out.groupby('width').maximum.max()
    print(agg)
    save(RES/'strip_counts066.json',dict(windows=len(dev),draws_per_window=N,length=2*HALF_LENGTH,
          seed=661301,source=digest(OUTFILE),catalog=digest(OUT/'clean.parquet'),
          counts=agg.reset_index().to_dict('records')))


if __name__=='__main__':
    main()
