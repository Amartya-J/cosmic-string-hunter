"""Localization diagnostic on 100 fitting windows. No thresholds or new test fields."""
import argparse
import json
import shutil
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from .base import ROOT,RES,OUT,C,digest,rng,save
from .fields import N,detect,tile,windows
from .inject import inject,local_psf,assess
from . import search,search_candidate

BENCH=RES/'wide_benchmark.json'


def dev_models(im):
    # Same stellar kernel procedure as the pilot, limited to the development band.
    t=pd.read_parquet(OUT/'reference.parquet')
    t=t[t.x.between(32,6668)&t.y.between(32,20448)]
    t=t[(t.mu_class==2)&(t.flags_col==0)&t.mag_auto.between(18.5,22.8)&t.flux_radius.between(1,3.5)]
    kernels=[]
    pos=[]
    u,v=np.mgrid[-7:8,-7:8]
    for x,y in t[['x','y']].values:
        a=ndi.map_coordinates(windows(im,x,y,10),[u+10+y-round(y),v+10+x-round(x)],order=1)
        k=np.maximum(a-np.median(a),0)
        if not np.isfinite(k).all() or k.sum()<=0 or np.linalg.norm(np.array(ndi.center_of_mass(k))-7)>.8:
            continue
        kernels.append(k/k.sum())
        pos.append([x,y])
    if len(kernels)<5:
        raise ValueError('too few development stars')
    return cKDTree(pos),np.array(kernels)


def evaluate(i,seed,where,im,mask,models):
    x,y=where
    m=mask[y:y+N,x:x+N]
    level=300 if i%2==0 else 900
    kernel=local_psf(models,[x+N/2,y+N/2])
    a,g=inject(im[y:y+N,x:x+N],kernel,rng(661223,seed),3.2,level)
    xy=detect(a,m)
    points=np.vstack([p['points'] for p in g['truth']])
    out=dict(field=i,seed=seed,x=x,y=y,kind='SIMULATED',level=level,
             margin=min(points.min(),N-1-points.max()),theta=g['theta'],rho=g['rho'])
    old=search.pairs(a,m,xy)
    for label,edges,fn in [('pilot',old,search.search),('reverse',old[::-1],search.search),
                           ('candidate',search_candidate.pairs(a,m,xy),search_candidate.search)]:
        paths=fn(edges)
        stages=assess(edges,paths,xy,g)
        out['resolved']=stages['resolved']
        for k,path in paths.items():
            da=abs(path['theta']-g['theta'])
            dr=abs(path['rho']-g['rho']*(1 if da<90 else -1))
            for key,value in [('hit',stages['hit'+k]),('support',stages['support'+k]),
                              ('angle',min(da,180-da)),('offset',dr),('score',path['score'])]:
                out[f'{label}_{k}_{key}']=value
            if label=='candidate':
                out[f'ties_{k}']=path['tied_bins']
    return out


def main(bench):
    fields=json.loads((RES/'splits.json').read_text())['dev'][:100]
    if (digest(RES/'splits.json')!=json.loads((RES/'lock.json').read_text())['splits']
        or len(fields)!=100 or any(x<0 or x+N>6700 for x,y in fields)
        or json.loads((RES/'ingest.json').read_text())['registration']['median_px']>=1):
        raise ValueError('field or WCS mismatch')
    paths=[ROOT/'src'/s for s in ('review_wide.py','inject.py','search.py','search_candidate.py',
                                  'fields.py','base.py','ingest.py')]
    hashes={str(p.relative_to(ROOT)):digest(p) for p in paths+[RES/'splits.json',OUT/'reference.parquet',
                                                               OUT/'mask.fits',tile,ROOT/'configs/run_config.yaml']}
    if hashes[str(tile.relative_to(ROOT))]!=C['inputs']['066.fits']['sha256']:
        raise ValueError('input changed')
    if not bench:
        b=json.loads(BENCH.read_text())
        if len(b['times'])!=10 or hashes!=b['hashes'] or b['estimated_seconds']>900 or shutil.disk_usage(ROOT).free<1e9:
            raise ValueError('timing or inputs')
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    models=dev_models(im)
    times=[]
    rows=[]
    for i in (range(0,100,10) if bench else range(100)):
        start=time.perf_counter()
        rows.append(evaluate(i,(1000 if bench else 2000)+i,fields[i],im,mask,models))
        times.append(time.perf_counter()-start)
        if i%10==0:
            print(i,round(sum(times),2),flush=True)
    if bench:
        save(BENCH,dict(kind='SIMULATED',times=times,estimated_seconds=sum(times)*10,
                        stars=len(models[1]),hashes=hashes))
    else:
        t=pd.DataFrame(rows)
        print(t.filter(like='_hit').sum(),sum(times))
        t.to_csv(RES/'review_wide.csv',index=False)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--benchmark',action='store_true')
    main(parser.parse_args().benchmark)
