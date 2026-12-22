"""Frozen development ablations. Reuse eligible edges and grid for every weight."""
from collections import defaultdict
from math import fsum
import json
import time
import sys
import shutil
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import OUT,ROOT,RES,C,digest,rng,save
from .fields import tile,detect
from .inject import inject,assess,local_psf
from .review_wide import dev_models
from .ingest import robust
from .search_candidate import pairs,disjoint

PLAN=ROOT/'configs/components.json'
SPEC=json.loads(PLAN.read_text())
SEED=SPEC['seed']
NAMES=SPEC['weights']
BENCH=RES/'component_benchmark.json'


def factors(p):
    c=max(0.,p['corr'])
    q=np.sqrt(p['ratio'])
    s=-p['size_diff_px']/3
    a=-np.deg2rad(p['angle_diff_deg'])/4
    e=1+max(0.,p['residual_sigma']-1)/4
    u=.25 if p['unresolved'] else 1.
    v=np.exp(s+a)
    return dict(geometry=1.,full=p['weight'],no_corr=q*v/e*u,no_flux=c*v/e*u,
                no_size=c*q*np.exp(a)/e*u,no_angle=c*q*np.exp(s)/e*u,
                no_residual=c*q*v*u,no_faint=c*q*v/e,corr_only=c)


def grid(rows):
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
    bins=defaultdict(list)
    for hb,ids in votes.items():
        bins[tuple(ids)].append(hb)
    return bins


def best(rows,bins,method):
    # Sum of all nonnegative edge weights bounds any disjoint subset.
    weights=[r['weight'] for r in rows]
    bounds=[(len(k) if method=='A' else fsum(map(weights.__getitem__,k)),k) for k in bins]
    top=0.
    winning=None
    count=0
    for bound,ids in sorted(bounds,key=lambda p:-p[0]):
        if bound<top or bound==0:
            break
        chosen,score=disjoint(rows,ids,method)
        if score<=0 or score<top:
            continue
        if score>top:
            top,winning,count=score,None,0
        for h,b in bins[ids]:
            count+=1
            angle=np.deg2rad(2*h)
            c,s=np.cos(angle),np.sin(angle)
            da=fsum(abs((rows[k]['phi']-angle+np.pi/2)%np.pi-np.pi/2) for k in chosen)
            dr=fsum(abs(rows[k]['mx']*c+rows[k]['my']*s-b*.12) for k in chosen)
            key=(da/len(chosen),dr/len(chosen),h,b,chosen)
            if winning is None or key<winning:
                winning=key
    _,_,h,b,chosen=winning or (0,0,0,0,())
    return dict(score=top,indices=list(chosen),theta=2*h,rho=b*.12,tied_bins=count)


def compare(rows,names):
    bins=grid(rows)
    weights=[factors(p) for p in rows]
    out={}
    for name in names:
        # Keep the same canonical ordering as the candidate for the unit objective.
        table=rows if name in ('geometry','full') else [
            dict(p,weight=w[name]) for p,w in zip(rows,weights)]
        out[name]=best(table,bins,'A' if name=='geometry' else 'B')
    return out


def scan(image,mask,names,truth=None):
    xy=detect(image,mask)
    edges=pairs(image,mask,xy)
    paths=compare(edges,names)
    bins=np.histogram([e['sep'] for e in edges],[.2,.8,1.6,3.2,5])[0]
    out=dict(sources=len(xy),npairs=len(edges),**{f'bin{i}':int(b) for i,b in enumerate(bins)})
    if truth is not None:
        out.update(assess(edges,paths,xy,truth),theta=truth['theta'],rho=truth['rho'])
    for name,p in paths.items():
        out[name]=p['score']
        for k in ('theta','rho','tied_bins'):
            out[name+'_'+k]=p[k]
    return out


def schedule(n,branch):
    if n%15:
        raise ValueError('unbalanced')
    cells=[(d,l) for d in C['splittings'] for l in C['levels']]
    g=rng(SEED,branch)
    return [cells[i] for _ in range(n//15) for i in g.permutation(15)]


def fingerprint():
    files=[PLAN,ROOT/'configs/run_config.yaml',RES/'splits.json']+[
        ROOT/'src'/(s+'.py') for s in ('base','fields','ingest','search','search_candidate',
                                    'inject','components','review_wide')]
    return {str(p.relative_to(ROOT)):digest(p) for p in files}


def development(bench):
    lock=json.loads((RES/'wide_benchmark.json').read_text())
    if any(digest(ROOT/p)!=v for p,v in lock['hashes'].items()):
        raise ValueError('development inputs changed')
    if not json.loads((RES/'ingest.json').read_text())['registration']['pass']:
        raise ValueError('failed registration')
    n=SPEC['fit_windows']
    fields=json.loads((RES/'splits.json').read_text())['dev'][:n]
    if len(fields)!=90 or any(x+512>6700 for x,y in fields):
        raise ValueError('development only')
    if not bench:
        b=json.loads(BENCH.read_text())
        if (len(b['seconds'])!=10 or b['code']!=fingerprint() or
                b['projected_s']>1200 or shutil.disk_usage(ROOT).free<2e9):
            raise ValueError('timing or input failure')
    im=fits.getdata(tile,memmap=True)
    m=fits.getdata(OUT/'mask.fits',memmap=True)
    models=dev_models(im)
    cells=schedule(n,1)
    rows=[]
    times=[]
    for i in (range(0,n,9) if bench else range(n)):
        start=time.perf_counter()
        x,y=fields[i]
        a=im[y:y+512,x:x+512]
        mask=m[y:y+512,x:x+512]
        d,l=cells[i]
        k=local_psf(models,[x+256,y+256])
        trial,g=inject(a,k,rng(SEED,2 if bench else 3,i),d,l)
        base=dict(field=i,x=x,y=y,split=d,level=l)
        rows.append(dict(**base,kind='SIMULATED',**scan(trial,mask,NAMES,g)))
        rows.append(dict(**base,kind='OBSERVED',**scan(a,mask,NAMES)))
        times.append(time.perf_counter()-start)
        if bench or i%10==0:
            print(i,round(sum(times),3),flush=True)
    if bench:
        save(BENCH,dict(code=fingerprint(),seconds=times,projected_s=sum(times)*n/10,
                        free_bytes=shutil.disk_usage(ROOT).free))
    else:
        t=pd.DataFrame(rows)
        t.to_csv(RES/'component_fit.csv',index=False)
        print(t.filter(regex='^hit').sum(),sum(times))


if __name__=='__main__':
    development('--benchmark' in sys.argv)
