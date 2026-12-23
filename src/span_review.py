"""Post hoc review only. Measure how many matched peaks share connected light."""
import json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter,label
from astropy.io import fits
from astropy.wcs import WCS
from .base import RES,digest
from .prepare099 import HERE,LOCK,MASK
from .components import detect,pairs,disjoint
from .ingest import robust
from .span_stress import TABLE,SUMMARY,SPEC

REVIEW=RES/'span_review099.csv'


def labels(a,m):
    good=(m>0)&np.isfinite(a)
    z=gaussian_filter(np.where(good,a,0).astype('f4'),1.3)
    sample=z[::4,::4][good[::4,::4]]
    above=good&(z>np.median(sample)+4.5*robust(sample))
    return label(above,structure=np.ones((3,3)))[0]


def group_ids(seg,xy):
    # Use the closest above-threshold pixel within two pixels of each centroid.
    out=[]
    for u,v in xy:
        x,y=round(u),round(v)
        group=seg[y-2:y+3,x-2:x+3]
        j,i=np.nonzero(group)
        d=(i+x-2-u)**2+(j+y-2-v)**2
        if len(d) and min(d)<=4:
            k=np.argmin(d)
            out.append(group[j[k],i[k]])
        else:
            out.append(0)
    return np.asarray(out,dtype=int)


def recover_bin(a,m,row):
    xy=detect(a,m)
    edges=pairs(a,m,xy)
    # Independently reconstruct the reported bin and its exact assignment.
    a0=np.deg2rad(row.angle)
    ids=[]
    for k,e in enumerate(edges):
        delta=(round(np.rad2deg(e['phi'])/2)-row.angle/2+45)%90-45
        offset=e['mx']*np.cos(a0)+e['my']*np.sin(a0)
        if abs(delta)<=3 and abs(offset-row.offset)<=.09+.5*e['sep']:
            ids.append(k)
    chosen,score=disjoint(edges,ids,'B')
    if abs(score-row.full)>1.e-12 or len(chosen)!=row.selected:
        raise ValueError('path mismatch')
    return xy,edges,chosen


def review(im,mask,w,row):
    x,y=int(row.x),int(row.y)
    s=np.s_[y:y+512,x:x+512]
    a=im[s].astype('f4')
    m=mask[s]
    xy,edges,chosen=recover_bin(a,m,row)
    groups=group_ids(labels(a,m),xy)
    idx=np.array([[edges[k]['i'],edges[k]['j']] for k in chosen])
    g=groups[idx]
    freq=np.bincount(g.ravel())
    ra,dec=w.all_pix2world([[x+256,y+256]],0)[0]
    return dict(field=int(row.field),center_ra=ra,center_dec=dec,score=row.full,
                span=row.span,retained=row.span>=SPEC['min_span'],selected=len(g),
                same_region=int(((g[:,0]==g[:,1])&(g[:,0]>0)).sum()),
                largest_region_endpoints=int(max(freq[1:],default=0)),
                unidentified=int(freq[0]),regions=int((freq[1:]>0).sum()))


def check_short(im,m,fields,t,cut):
    from .span_stress import render
    from .review_wide import dev_models
    from .fields import tile
    from .inject import match
    from .crowding066 import spread
    models=dev_models(fits.getdata(tile,memmap=True))
    backgrounds=(im,m,models,fields['sets']['injection'])
    rows=[]
    for v in t[(t.arm=='SHORT')&t.hitfull.eq(True)&(t.full>cut)&(t.span>=1.5)].itertuples():
        a,mask,g=render(backgrounds,int(v.field),'SHORT')
        xy,edges,chosen=recover_bin(a,mask,v)
        ids,_=match(xy,g)
        genuine=[k for k in chosen if tuple(sorted([edges[k]['i'],edges[k]['j']])) in ids]
        if len(genuine)!=v.supportfull:
            raise ValueError('truth mismatch')
        rows.append(dict(field=v.field,selected=len(chosen),matched=len(genuine),span=v.span,
                         matched_span=spread(edges,genuine,v.angle,'full')))
    pd.DataFrame(rows).to_csv(RES/'span_short099.csv',index=False)


def main():
    report=json.loads(SUMMARY.read_text())
    fields=json.loads(LOCK.read_text())
    if digest(TABLE)!=report['table'] or digest(MASK)!=fields['mask']:
        raise ValueError('input drift')
    sci=HERE/'sci.fits'
    if digest(sci)!=json.loads((RES/'strip099.json').read_text())['files']['sci']['sha256']:
        raise ValueError('image drift')
    im,h=fits.getdata(sci,header=True,memmap=True)
    w=WCS(h,naxis=2)
    m=fits.getdata(MASK,memmap=True)
    t=pd.read_csv(TABLE,float_precision='round_trip')
    alerts=t[(t.arm=='OBSERVED')&(t.full>report['cutoff'])]
    r=pd.DataFrame([review(im,m,w,row) for row in alerts.itertuples()])
    r.to_csv(REVIEW,index=False)
    print(r.to_string(index=False))
    check_short(im,m,fields,t,report['cutoff'])


if __name__=='__main__':
    main()
