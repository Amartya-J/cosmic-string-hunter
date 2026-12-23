"""Paired length study on the same 066 lines. No image injections or re-fitting."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import OUT,RES,digest,rng,save
from .photoz066 import load,associations,widths
from .strip_counts066 import N
from .search import S

LENGTHS=[10.08,32.64,60.,120.]
OUTPUT=RES/'length066.csv'
REPORT=RES/'length066.json'
COORD=RES/'length_sources066.csv'
LIMIT=np.array([6668.,20448.])


def cohort(mask,center,n,t,offset):
    """Require full extent in band, plus 98% usable at each of three parallel traces."""
    base=center+offset[:,None]*n/S
    half=LENGTHS[-1]/(2*S)
    radius=abs(t)*half+abs(n)*(.4/S)
    fits_band=((base-radius>=32)&(base+radius<=LIMIT)).all(axis=1)
    idx=np.flatnonzero(fits_band)
    accepted=np.zeros(len(n),bool)
    for first in range(0,len(idx),16):
        take=idx[first:first+16]
        points=base[take,None,:]+np.arange(-half,half+1)[None,:,None]*t[take,None,:]
        ok=np.ones(len(take),bool)
        for du in [-.4,0,.4]:
            x,y=np.rint(points+du*n[take,None,:]/S).astype(int).transpose(2,0,1)
            ok&=mask[y,x].mean(axis=1)>=.98
        accepted[take]=ok
    return fits_band,accepted


def project(xy,n,t,offset,w):
    along=abs(t@xy.T)
    across=abs(n@xy.T-offset[:,None])
    inside=(across<=w/2)&(w>0)
    return np.array([(inside&(along<=length/2)).sum(axis=1) for length in LENGTHS])


def inputs():
    lock=json.loads((RES/'selection_lock.json').read_text())
    if (digest(RES/'splits.json')!=lock['splits'] or any(digest(OUT/p)!=lock['inputs'][p]
            for p in ['mask.fits','clean.parquet','reference.parquet'])):
        raise ValueError('catalog or mask drift')
    a=pd.read_parquet(OUT/'clean.parquet')
    a=a[a.x.between(32,6668)&a.y.between(32,20448)].reset_index(drop=True)
    c=associations(a.assign(u=a.x,v=a.y,field=-1),pd.read_parquet(OUT/'reference.parquet'),load())
    c=c.rename(columns=dict(u='x',v='y')).drop(columns='field')
    if not c.id.is_unique:
        raise ValueError('duplicate ACS object')
    c['lp']=widths(c.classic_lp_zbest)
    c['ez']=widths(c.classic_ez_z_phot)
    c['fixed']=.8
    c['ceiling']=.5184
    return c,fits.getdata(OUT/'mask.fits',memmap=True)


def run():
    c,m=inputs()
    c.to_csv(COORD,index=False)
    dev=json.loads((RES/'splits.json').read_text())['dev']
    prev=pd.read_csv(RES/'photoz_counts066.csv').set_index(['field','model'])
    fixed=pd.read_csv(RES/'strip_counts066.csv').query('width==0.8').set_index('field')
    rows=[]
    for i,(x,y) in enumerate(dev):
        center=np.array([x+256,y+256])
        g=rng(661301,i)
        a=g.uniform(0,np.pi,N)
        offset=g.uniform(-.75,.75,N)
        n=np.column_stack([np.cos(a),np.sin(a)])
        t=np.column_stack([-np.sin(a),np.cos(a)])
        inside,keep=cohort(m,center,n,t,offset)
        xy=(c[['x','y']].values-center)*S
        near=(abs(xy)<=61).all(axis=1)
        for model in ['fixed','ceiling','lp','ez']:
            counts=project(xy[near],n,t,offset,c[model].values[near])
            old=counts[0]
            check=fixed.loc[i] if model=='fixed' else prev.loc[i,model]
            if (old.sum(),(old==0).sum(),(old==1).sum(),(old>=2).sum(),old.max())!=(
                    check.total,check.zero,check.one,check.two_plus,check.maximum):
                raise ValueError(f'short-strip mismatch {i} {model}')
            for length,nums in zip(LENGTHS,counts):
                v=nums[keep]
                rows.append(dict(field=i,length=length,model=model,in_band=int(inside.sum()),n=len(v),
                    zero=int((v==0).sum()),one=int((v==1).sum()),two_plus=int((v>=2).sum()),
                    three_plus=int((v>=3).sum()),six_plus=int((v>=6).sum()),total=int(v.sum()),
                    maximum=int(v.max(initial=0))))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUTPUT,index=False)
    groups=tab.groupby(['model','length'])
    report=groups[['in_band','n','zero','one','two_plus','three_plus','six_plus','total']].sum()
    report['maximum']=groups.maximum.max()
    report['windows']=groups.n.agg(lambda s:int((s>0).sum()))
    print(report.to_string())
    save(REPORT,dict(centers=len(c),redshifts=int(c.used.sum()),sources=digest(COORD),table=digest(OUTPUT),
                     matched_short_summaries=len(dev)*4,results=report.reset_index().to_dict('records')))


if __name__=='__main__':
    run()
