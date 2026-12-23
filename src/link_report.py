"""Cross-fitted calls and sky-coordinate audit of the contiguous experiment."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from .base import RES,digest,save
from .linked066 import ROWS,REPORT,FIELDS,TIMING,WORK,SPEC,KEYS,tile,signature,S

CALLS=RES/'link_calls066.csv'
SKY=RES/'link_sky066.csv'


def calls(t):
    summary={}
    out=[]
    for k in KEYS:
        v=t[['field','arm','fold']].copy()
        v['method']=k
        v['score']=t[k+'_score']
        for fold in sorted(v.fold.unique()):
            ref=v[(v.fold!=fold)&(v.arm=='ORIGINAL')]
            if len(ref)<20 or not ref.field.is_unique:
                raise ValueError('calibration')
            cut=np.sort(ref.score)[-int((len(ref)+1)*SPEC['target'])]
            v.loc[v.fold==fold,'cut']=cut
        v['alert']=v.score>v.cut
        v['localized']=(t[k+'_lower_true'].eq(True)&t[k+'_upper_true'].eq(True)
                        &t[k+'_error'].le(.6)&t[k+'_angle_error'].le(6))
        v['recovered']=v.alert&v.localized
        out.append(v)
        summary[k]={}
        for arm in SPEC['arms']:
            a=v[v.arm==arm]
            counts=dict(n=len(a),alerts=int(a.alert.sum()))
            if arm in ('ALIGNED','OUTER_ONLY'):
                counts.update(localized=int(a.localized.sum()),recovered=int(a.recovered.sum()))
            summary[k][arm]=counts
    return pd.concat(out,ignore_index=True),summary


def sky(t):
    w=WCS(fits.getheader(tile),naxis=2)
    rows=[]
    for r in t[t.arm=='ORIGINAL'].itertuples():
        for k in KEYS:
            if getattr(r,k+'_score')<=0:
                continue
            a=np.deg2rad(getattr(r,k+'_theta'))
            n=np.array([np.cos(a),np.sin(a)])
            anchor=np.array([r.x+256.,r.y+768.])+n*getattr(r,k+'_rho')/S
            direction=np.array([-n[1],n[0]])
            # Intersect with the full image boundary. No extension beyond the data.
            low,high=-np.inf,np.inf
            for b,d,p,size in zip([r.x,r.y],direction,anchor,[512,1536]):
                if abs(d)<1e-12:
                    if not b<=p<=b+size:
                        low=high
                        break
                    continue
                u,v=sorted([(b-p)/d,(b+size-p)/d])
                low=max(low,u)
                high=min(high,v)
            if low>=high:
                continue
            pts=anchor+np.array([[low],[high]])*direction
            ra_dec=w.all_pix2world(pts,0)
            if np.max(abs(w.all_world2pix(ra_dec,0)-pts))>1.e-4:
                raise ValueError('WCS round trip')
            rows.append(dict(field=r.field,method=k,ra1=ra_dec[0,0],dec1=ra_dec[0,1],
                             ra2=ra_dec[1,0],dec2=ra_dec[1,1],length=(high-low)*S))
    return pd.DataFrame(rows)


def main():
    if json.loads(TIMING.read_text())['inputs']!=signature():
        raise ValueError('changed detector')
    t=pd.read_csv(ROWS,float_precision='round_trip')
    f=pd.read_csv(FIELDS)
    if not t[['field','x','y','fold']].equals(f.loc[f.index.repeat(5),['field','x','y','fold']].reset_index(drop=True)):
        raise ValueError('field mismatch')
    if t.arm.tolist()!=SPEC['arms']*len(f):
        raise ValueError('arm mismatch')
    v,summary=calls(t)
    v.to_csv(CALLS,index=False)
    sky(t).to_csv(SKY,index=False)
    seams=t[t.arm=='SEAMS']
    result=dict(inputs={p.name:digest(p) for p in [ROWS,CALLS,SKY,FIELDS,TIMING]},counts=summary,
                boundary_pairs=len(seams)*2,joined=int(seams.seam_joined.sum()),
                clipped=int(seams.seam_clipped.sum()),
                seconds=sum(json.loads((WORK/f'{i}.json').read_text())['seconds'] for i in f.field))
    save(REPORT,result)
    print(result)


if __name__=='__main__':
    main()
