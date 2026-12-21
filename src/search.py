"""A and B share exactly one Hough grid. Normal points along the pair."""
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from .base import C

S=C['scale']
Y,X=np.mgrid[-10:11,-10:11]
R2=X**2+Y**2
def project(ra,dec,ra0,dec0):
    """Gnomonic plane, arcsec increasing leftward on the sky (image +x)."""
    a,d,b=np.deg2rad(np.asarray(ra)-ra0),np.deg2rad(dec),np.deg2rad(dec0)
    z=np.sin(b)*np.sin(d)+np.cos(b)*np.cos(d)*np.cos(a)
    return np.rad2deg(np.stack([-np.cos(d)*np.sin(a),np.cos(b)*np.sin(d)-np.sin(b)*np.cos(d)*np.cos(a)],-1)/z[...,None])*3600
def neighbors(xy):
    low,high=C['range_arcsec']
    ij=cKDTree(xy).query_pairs(high,output_type='ndarray')
    delta=xy[ij[:,1]]-xy[ij[:,0]]
    sep=np.linalg.norm(delta,axis=1)
    k=sep>=low
    return ij[k],sep[k],np.arctan2(delta[k,1],delta[k,0])%np.pi
def stamp(im,mask,xy,i,tree):
    x,y=xy[i]
    if min(x,y,im.shape[1]-1-x,im.shape[0]-1-y)<11:raise ValueError('edge')
    u,v=X+x,Y+y
    a=map_coordinates(im,[v,u],order=1,output=float)
    ok=np.isfinite(a)&(map_coordinates(mask,[v,u],order=0)>0)
    for j in tree.query_ball_point(xy[i],24):
        if i!=j: ok &= (u-xy[j,0])**2+(v-xy[j,1])**2>np.maximum(16,R2)
    sky=a[ok&(R2>64)]
    if len(sky)<20 or not ok[10,10]:raise ValueError('masked')
    bg=np.median(sky)
    sig=max(1e-12,np.median(abs(sky-bg))*1.4826)
    return a-bg,ok,sig
def shape(a,ok,sigma):
    w=np.where(ok,np.maximum(a-sigma,0),0)
    f=max(float(w.sum()),1e-12)
    q=((X**2-Y**2)*w).sum()/f
    u=(2*X*Y*w).sum()/f
    return f,np.sqrt((R2*w).sum()/f),.5*np.arctan2(u,q)
def compare(left,right):
    a,m,s=left
    b,n,t=right
    sel=m&n&(R2<=49)
    if sel.sum()<30:raise ValueError('insufficient pixels')
    f,r,p=shape(a,sel,s)
    g,l,q=shape(b,sel,t)
    u,v=a[sel],b[sel]
    rms=np.sqrt(np.mean((u-v)**2)/(s*s+t*t))
    u=u-u.mean()
    v=v-v.mean()
    corr=np.clip(u@v/max(1e-20,np.linalg.norm(u)*np.linalg.norm(v)),-1,1)
    ratio=min(f,g)/max(f,g)
    angle=abs((p-q+np.pi/2)%np.pi-np.pi/2)
    sn=min(f/s,g/t)/np.sqrt(len(u))
    unresolved=sn<6 or min(r,l)<1.5
    partial=ratio<.55 or (corr>.4 and rms>3)
    weight=max(0,corr)*np.sqrt(ratio)*np.exp(-abs(r-l)/3-angle/4)/(1+max(0,rms-1)/4)
    return dict(ratio=ratio,size_diff_px=abs(r-l),angle_diff_deg=np.rad2deg(angle),corr=corr,
        residual_sigma=rms,snr=sn,partial=bool(partial),unresolved=bool(unresolved),
        weight=weight*(.25 if unresolved else 1),invalid=False)
def pairs(im,mask,xy,origin=None,plane=None):
    xy=np.asarray(xy,float).reshape(-1,2)
    if origin is None:origin=np.array(im.shape[::-1])/2
    coords=(xy-origin)*S if plane is None else plane
    ij,sep,phi=neighbors(coords)
    tree=cKDTree(xy)
    stamps={}
    rows=[]
    for (i,j),d,ang in zip(ij,sep,phi):
        mx,my=(coords[i]+coords[j])/2
        row=dict(i=i,j=j,x1=xy[i,0],y1=xy[i,1],x2=xy[j,0],y2=xy[j,1],mx=mx,my=my,sep=d,phi=ang)
        try:
            for k in (i,j):
                if k not in stamps: stamps[k]=stamp(im,mask,xy,k,tree)
            row.update(compare(stamps[i],stamps[j]))
        except ValueError:
            row.update(weight=0.,invalid=True,partial=False,unresolved=True)
        rows.append(row)
    return rows
def support(rows,idx,method,omit=-1):
    used=set()
    keep=[]
    for k in sorted(idx,key=lambda k:(-rows[k]['weight'] if method=='B' else 0,k)):
        a=rows[k]
        if k==omit or a['i'] in used or a['j'] in used or (method=='B' and a['weight']<=0):continue
        keep.append(k)
        used.update([a['i'],a['j']])
    return keep,sum(1 if method=='A' else rows[k]['weight'] for k in keep)
def search(rows,width=1.,angular=6):
    votes=defaultdict(list)
    for k,p in enumerate(rows):
        center=round(np.rad2deg(p['phi'])/2)
        for h in sorted(range(center-angular//2,center+angular//2+1),key=lambda v:abs(v-center)):
            h%=90
            a=np.deg2rad(h*2)
            rho=p['mx']*np.cos(a)+p['my']*np.sin(a)
            band=width*(.09+.5*p['sep'])
            for b in sorted(range(int(np.ceil((rho-band)/.12)),int(np.floor((rho+band)/.12))+1),key=lambda v:abs(v*.12-rho)):
                votes[h,b].append(k)
    best={}
    for m in 'AB':
        top=dict(score=0,indices=[],theta=0.,rho=0.,drop=0.,band=0.)
        for (h,b),idx in votes.items():
            if len(idx)<=top['score']:continue
            keep,score=support(rows,idx,m)
            if score>top['score']:
                _,after=support(rows,idx,m,keep[0])
                top=dict(score=score,indices=keep,theta=h*2,rho=b*.12,drop=score-after,
                         band=max(width*(.09+.5*rows[k]['sep']) for k in keep))
        best[m]=top
    return best
