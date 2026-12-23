"""Independent outer-score replay on original, aligned, two-source and rotated images.

Geometric membership is computed from residuals rather than grouped votes.
The same stamp comparison and source finder are intentional.
"""
import json
import time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .linked066 import (WORK,ROWS,FIELDS,TIMING,render,load_fit,detect,S,CENTER,match,
                        digest,RES,signature)
from .search_candidate import stamp,compare

AUDIT=RES/'link_audit066.csv'


def outer(a,m,xy):
    tree=cKDTree(xy)
    pos=(xy-CENTER)*S
    pairs=cKDTree(pos).query_pairs(5.,output_type='ndarray')
    ends=[]
    cuts={}
    for i,j in pairs:
        i,j=sorted((int(i),int(j)),key=lambda k:tuple(xy[k]))
        mx,my=(pos[i]+pos[j])/2
        if -7.68<=my<7.68:
            continue
        dx,dy=pos[j]-pos[i]
        sep=np.linalg.norm(pos[j]-pos[i])
        if sep<.2:
            continue
        for index in [i,j]:
            if index not in cuts:
                try:
                    cuts[index]=stamp(a,m,xy,index,tree)
                except ValueError:
                    cuts[index]=None
        if cuts[i] is None or cuts[j] is None:
            continue
        try:
            weight=compare(cuts[i],cuts[j])['weight']
        except ValueError:
            continue
        if weight>0:
            phi=np.arctan2(dy,dx)%np.pi
            ends.append((-weight,mx,my,phi,sep,i,j))
    return sorted(ends)


def replay(edges):
    # Each side votes separately in decreasing weight order. The first edge
    # visiting a bin is its strongest. No global pair assignment is used.
    sides=[{},{}]
    for edge in edges:
        neg,mx,my,phi,sep,i,j=edge
        side=sides[int(my>=7.68)]
        bin_id=round(np.rad2deg(phi)/2)
        for h in range(bin_id-3,bin_id+4):
            theta=h%90
            a=np.deg2rad(2*theta)
            rho=mx*np.cos(a)+my*np.sin(a)
            radius=.09+.5*sep
            for b in range(int(np.ceil((rho-radius)/.12)),int(np.floor((rho+radius)/.12))+1):
                side.setdefault((theta,b),edge)
    common=sides[0].keys()&sides[1].keys()
    if not common:
        return 0.,0.,0.,[]
    def rank(key):
        h,b=key
        a=np.deg2rad(2*h)
        both=[s[key] for s in sides]
        w=sorted(e[0] for e in both)
        da=sum(abs((e[3]-a+np.pi/2)%np.pi-np.pi/2) for e in both)
        dr=sum(abs(e[1]*np.cos(a)+e[2]*np.sin(a)-b*.12) for e in both)
        return w[1],w[0],da,dr,h,b
    which=min(common,key=rank)
    return -rank(which)[0],2*which[0],.12*which[1],[s[which] for s in sides]


def inspect(im,mask,models,r):
    s=np.s_[r.y:r.y+1536,r.x:r.x+512]
    a,g=render(im[s],models,r,r.arm)
    xy=detect(a,mask[s])
    if len(xy)!=r.sources:
        raise ValueError('detection drift')
    score,theta,rho,keep=replay(outer(a,mask[s],xy))
    if [score,theta,rho]!=[r.ends_score,r.ends_theta,r.ends_rho]:
        raise ValueError(f'score or line mismatch {r.field} {r.arm}')
    ids={} if g is None else match(xy,g)[0]
    row=dict(field=r.field,arm=r.arm,score=score,theta=theta,rho=rho)
    for prefix,e in zip(['lower','upper'],keep):
        key=tuple(sorted(e[-2:]))
        label=g['truth'][ids[key]]['label'] if key in ids else -1
        row.update({prefix+'_'+k:v for k,v in dict(i=e[-2],j=e[-1],mx=e[1],my=e[2],
                   sep=e[4],weight=-e[0],truth=label).items()})
    return row


def main():
    if signature()!=json.loads(TIMING.read_text())['inputs']:
        raise ValueError('lock drift')
    im,m,models,_=load_fit()
    audit=[]
    for field in pd.read_csv(FIELDS).field:
        p=WORK/f'{field}.json'
        if not p.exists():
            print('awaiting',field,flush=True)
        while not p.exists():
            time.sleep(2)
        d=json.loads(p.read_text())
        if d['lock']!=digest(TIMING):
            raise ValueError('shard drift')
        for r in pd.DataFrame(d['records']).itertuples():
            if r.arm!='SEAMS':
                audit.append(inspect(im,m,models,r))
        if field%10==0:
            print(field,flush=True)
    pd.DataFrame(audit).to_csv(AUDIT,index=False)
    print(len(audit),'scores and fitted lines reproduced')


if __name__=='__main__':
    main()
