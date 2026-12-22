"""Post hoc attribution at the saved winning bins. Never adjusts a score or cutoff."""
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import RES,OUT,save
from .prepare089 import MASK,HERE
from .inspect089 import flagged
from .components import grid,disjoint,pairs,detect


def streak(a):
    # Visually chosen top strip of field 168. Fit from image columns, without pair coordinates.
    x=np.arange(65,511,10)
    y=np.array([np.argmax(np.median(a[:110,i-5:i+5],axis=1)) for i in x])
    from scipy.stats import theilslopes
    k,b=theilslopes(y,x)[:2]
    good=abs(y-k*x-b)<=4
    k,b=np.polyfit(x[good],y[good],1)
    return float(k),float(b),int(good.sum()),len(x)


def main():
    images=fits.getdata(HERE/'sci.fits',memmap=True)
    mask=fits.getdata(MASK,memmap=True)
    rows=[]
    for p in flagged().itertuples():
        cut=np.s_[p.y:p.y+512,p.x:p.x+512]
        a=images[cut].astype('f4')
        m=mask[cut]
        xy=detect(a,m)
        edges=pairs(a,m,xy)
        bins=grid(edges)
        if p.field==168:
            k,b,good,n=streak(a)
        for name in ('geometry','full'):
            if not getattr(p,name+'_alarm'):
                continue
            key=round(getattr(p,name+'_theta')/2),round(getattr(p,name+'_rho')/.12)
            ids,= [ids for ids,keys in bins.items() if key in keys]
            keep,score=disjoint(edges,ids,'A' if name=='geometry' else 'B')
            if abs(score-getattr(p,name))>1e-12:
                raise ValueError('winning bin failed to reproduce')
            for j in keep:
                e=edges[j]
                u,v=xy[e['i']],xy[e['j']]
                rows.append(dict(field=p.field,method=name,i=e['i'],j=e['j'],x1=u[0],y1=u[1],
                    x2=v[0],y2=v[1],separation_arcsec=e['sep'],corr=e['corr'],
                    contribution=1. if name=='geometry' else e['weight']))
    t=pd.DataFrame(rows)
    t.to_csv(RES/'alert_pairs089.csv',index=False)
    s=t[t.field==168]
    d=np.vstack([abs(s['y'+i]-k*s['x'+i]-b)/np.hypot(1,k) for i in '12'])
    out=dict(field=168,post_hoc=True,slope=k,intercept=b,columns=n,inliers=good,
             pairs=len(s),max_distance_px=d.max(),median_distance_px=np.median(d),
             fraction_score_within={str(r):s.contribution.values[(d<=r).all(0)].sum()/s.contribution.sum()
                                    for r in [1,2,3,5]})
    save(RES/'ridge089.json',out)
    print(out)
    print(s[['x1','y1','x2','y2','contribution']])


if __name__=='__main__':
    main()
