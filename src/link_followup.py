"""Exploratory continuation check. Extend original lines without refitting."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from .linked066 import ROWS,KEYS,S,tile,detect,pairs,OUT,RES,digest,save
from .link_report import CALLS

OUTPUT=RES/'link_extensions066.csv'
SUMMARY=RES/'link_extensions066.json'
SHIFTS=[0.,-3.6,-2.4,-1.2,1.2,2.4,3.6]


def continuation(x,y,angle,rho,side):
    """Center the neighboring patch on the predicted line with a 32px gap."""
    a=np.deg2rad(angle)
    n=np.array([np.cos(a),np.sin(a)])
    if abs(n[0])<1.e-8:
        raise ValueError('parallel to boundary')
    dy=side*(768+32+256)
    dx=(rho/S-dy*n[1])/n[0]
    u=x+round(dx)
    v=y+768+dy-256
    delta=rho-S*(n[0]*(u-x)+n[1]*dy)
    return u,v,n,delta


def strongest(edges,theta,n,delta):
    chosen=[]
    for e in edges:
        k=round(np.rad2deg(e['phi'])/2)
        if abs((k-theta/2+45)%90-45)>3:
            continue
        residual=e['mx']*n[0]+e['my']*n[1]-delta
        if abs(residual)<=.09+.5*e['sep'] and e['weight']>0:
            chosen.append(e['weight'])
    return len(chosen),float(max(chosen,default=0))


def evaluate(im,mask,r,side):
    u,v,n,offset=continuation(r.x,r.y,r.ends_theta,r.ends_rho,side)
    row=dict(field=r.field,alert=r.alert,side=side,x=u,y=v,theta=r.ends_theta,
             offset=offset,cut=r.cut)
    if u<32 or u+512>6668 or v<32 or v+512>20448:
        return [dict(**row,status='outside')]
    s=np.s_[v:v+512,u:u+512]
    m=mask[s]
    row['usable']=m.mean()
    if m.mean()<.98:
        return [dict(**row,status='masked')]
    a=im[s].astype('f4')
    xy=detect(a,m)
    edges=pairs(a,m,xy)
    records=[]
    for shift in SHIFTS:
        count,score=strongest(edges,r.ends_theta,n,offset+shift)
        records.append(dict(**row,status='tested',shift=shift,eligible=count,score=score,
                            support=score>r.cut))
    return records


def main():
    lock=json.loads((RES/'wide_benchmark.json').read_text())['hashes']
    for p in (tile,OUT/'mask.fits'):
        if digest(p)!=lock[str(p.relative_to(RES.parent))]:
            raise ValueError('image drift')
    im=fits.getdata(tile,memmap=True)
    m=fits.getdata(OUT/'mask.fits',memmap=True)
    t=pd.read_csv(ROWS,float_precision='round_trip')
    c=pd.read_csv(CALLS,float_precision='round_trip')
    selected=t.merge(c.query("method=='ends' and arm=='ORIGINAL'"),on=['field','arm','fold'])
    records=[]
    for r in selected[selected.ends_score>0].itertuples():
        for side in [-1,1]:
            records.extend(evaluate(im,m,r,side))
    data=pd.DataFrame(records)
    data.to_csv(OUTPUT,index=False)
    report=dict(input=digest(ROWS),calls=digest(CALLS),output=digest(OUTPUT))
    for name,s in [('all',data),('alerts',data[data.alert])]:
        good=s[s.status=='tested']
        fixed=good[good['shift']==0]
        offset=good[good['shift']!=0]
        report[name]=dict(lines=s.field.nunique(),masked=len(s[s.status=='masked']),
                          outside=len(s[s.status=='outside']),tested=len(fixed),
                          supported=int(fixed.support.sum()),offset_tests=len(offset),
                          offset_supported=int(offset.support.sum()))
    print(report)
    save(SUMMARY,report)


if __name__=='__main__':
    main()
