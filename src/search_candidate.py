"""Uncalibrated research prototype. Never use pilot score thresholds on these outputs."""
from collections import defaultdict
from functools import lru_cache
from math import fsum

import numpy as np
import networkx as nx
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

from .search import S, X, Y, R2, compare, neighbors


def stamp(image, mask, xy, i, tree):
    x,y=xy[i]
    if min(x,y,image.shape[1]-1-x,image.shape[0]-1-y)<11:
        raise ValueError('edge')
    u,v=X+x,Y+y
    # Explicitly check every contributor with a nonzero bilinear coefficient.
    ok=np.ones_like(u,dtype=bool)
    for xx in (np.floor(u).astype(int),np.ceil(u).astype(int)):
        for yy in (np.floor(v).astype(int),np.ceil(v).astype(int)):
            ok &= (mask[yy,xx]>0)&np.isfinite(image[yy,xx])
    a=map_coordinates(image,[v,u],order=1,output=float)
    ok &= np.isfinite(a)
    for j in tree.query_ball_point(xy[i],24):
        if j!=i:
            ok &= (u-xy[j,0])**2+(v-xy[j,1])**2>np.maximum(16,R2)
    sky=a[ok&(R2>64)]
    if len(sky)<20 or not ok[10,10]:
        raise ValueError('masked')
    bg=np.median(sky)
    return np.where(ok,a-bg,0.),ok,max(1.e-12,np.median(abs(sky-bg))*1.4826)


def pairs(image, mask, xy):
    """Canonical coordinate order. Invalid pairs are excluded for both rankings."""
    xy=np.asarray(xy,dtype=float).reshape(-1,2)
    coords=(xy-np.array(image.shape[::-1])/2)*S
    tree=cKDTree(xy)
    cuts={}
    rows=[]
    for edge,sep,_ in zip(*neighbors(coords)):
        i,j=sorted(edge,key=lambda k:tuple(xy[k]))
        dx,dy=coords[j]-coords[i]
        mx,my=(coords[i]+coords[j])/2
        try:
            for k in [i,j]:
                if k not in cuts:
                    cuts[k]=stamp(image,mask,xy,k,tree)
            metrics=compare(cuts[i],cuts[j])
        except ValueError:
            continue
        rows.append(dict(i=int(i),j=int(j),mx=mx,my=my,phi=np.arctan2(dy,dx)%np.pi,
                         sep=sep,**metrics))
    return rows


def disjoint(rows, indices, method):
    """Maximum-weight matching with a common valid graph for each method."""
    def key(k):
        p=rows[k]
        return p['mx'],p['my'],p['phi'],p['sep'],p['weight']
    ids=sorted((k for k in indices if method=='A' or rows[k]['weight']>0),key=key)
    if not ids:
        return (),0.
    prices={i:1. if method=='A' else float(rows[i]['weight']) for i in ids}
    # Sum binary floats as integers with a common denominator for exact comparisons.
    denominator=max(w.as_integer_ratio()[1] for w in prices.values())
    values={i:int(w*denominator) for i,w in prices.items()}
    if len({rows[i][k] for i in ids for k in ('i','j')}) != 2*len(ids):
        graph=nx.Graph()
        for k in ids:
            a,b=int(rows[k]['i']),int(rows[k]['j'])
            if a==b or graph.has_edge(a,b):
                raise ValueError('expected one edge per distinct source pair')
            graph.add_edge(a,b,weight=values[k],index=k)
        chosen=nx.max_weight_matching(graph)
        ids=sorted((graph[a][b]['index'] for a,b in chosen),key=key)
    score=fsum(1 if method=='A' else rows[k]['weight'] for k in ids)
    return tuple(ids),score


def search(rows):
    """Same pilot voting grid, secondary order by angular then offset residuals."""
    votes=defaultdict(list)
    for k,p in enumerate(rows):
        if p.get('invalid',False):
            continue
        center=round(np.rad2deg(p['phi'])/2)
        for t in range(center-3,center+4):
            h=t%90
            a=np.deg2rad(2*h)
            r=p['mx']*np.cos(a)+p['my']*np.sin(a)
            band=.09+.5*p['sep']
            for b in range(int(np.ceil((r-band)/.12)),int(np.floor((r+band)/.12))+1):
                votes[h,b].append(k)

    @lru_cache(maxsize=8192)
    def solve(ids,method):
        return disjoint(rows,ids,method)

    best={}
    for method in ('A','B'):
        top=0.
        maxima=[]
        for (h,b),idx in sorted(votes.items(),key=lambda v:-len(v[1])):
            if len(idx)<top:
                break
            if method=='B' and fsum(rows[k]['weight'] for k in idx)<top:
                continue
            keep,score=solve(tuple(idx),method)
            if score<=0 or score<top:
                continue
            if score>top:
                top=score
                maxima=[]
            angle=np.deg2rad(2*h)
            angles=fsum(abs((rows[k]['phi']-angle+np.pi/2)%np.pi-np.pi/2) for k in keep)
            offsets=fsum(abs(rows[k]['mx']*np.cos(angle)+rows[k]['my']*np.sin(angle)-b*.12)
                         for k in keep)
            maxima.append((angles/len(keep),offsets/len(keep),h,b,keep))
        _,_,h,b,keep=min(maxima,default=(0,0,0,0,()))
        best[method]=dict(score=top,indices=list(keep),theta=2*h,rho=b*.12,
                          tied_bins=len(maxima),offsets_at_angle=sorted({
                              v[3]*.12 for v in maxima if v[2]==h}))
    return best
