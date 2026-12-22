"""Controlled photometry diagnostic. These are not simulated string paths."""
import json
import shutil
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .selection import (N, ROOT, RES, OUT, IMAGE, LOCK, tile, photometry, selected,
                        inputs, assign, brightness, sources, digest)
from .neighbor_sky import mask_sky
from .base import rng,save,now

SPEC = json.loads((ROOT/'configs/flux_probe.json').read_text())
RULE = json.loads(LOCK.read_text())['rule']


def profile(center, sigma, flux):
    """Render a known, already blurred Gaussian on a 41-pixel stamp."""
    x,y = center
    cx,cy = np.rint(center).astype(int)
    v,u = np.mgrid[-20:21,-20:21]
    shape = np.exp(-((u+cx-x)**2+(v+cy-y)**2)/(2*sigma**2))
    return np.s_[cy-20:cy+21,cx-20:cx+21], shape*(flux/shape.sum())


def scene(field, images, dev, reference, pilot):
    if not 0 <= field < 100:
        raise ValueError('outside development fit set')
    x,y = dev[field]
    s = np.s_[y:y+N,x:x+N]
    a,m,w = [data[s] for data in images]
    valid = (m>0)&np.isfinite(a)&(w>0)&np.isfinite(w)
    gen = rng(SPEC['seed_stream'],field,int(pilot))
    for pos in gen.uniform(80,N-80,(1000,2)):
        i,j = np.rint(pos).astype(int)
        if reference.query(pos+[x,y])[0]>60 and valid[j-60:j+61,i-60:i+61].all():
            break
    else:
        raise ValueError('no clear location')
    angle = gen.uniform(0,2*np.pi)
    sigma = SPEC['sigma_px'][field%2]
    flux = SPEC['flux'][(field//2)%2]
    area, model = profile(pos,sigma,flux)
    v,u = np.mgrid[-20:21,-20:21]
    ideal = model[u*u+v*v<=36].sum()
    base = a.astype(float)
    base[area] += model
    return base,valid,w,pos,np.array([np.cos(angle),np.sin(angle)]),sigma,flux,ideal


def evaluate(scene, sep):
    a,valid,w,pos,direction,sigma,flux,ideal = scene
    image = a.copy()
    truth = pos[None,:]
    if sep:
        other = pos+sep*direction
        area,model = profile(other,sigma,flux)
        image[area] += model
        truth = np.vstack([pos,other])
    detected = sources(image,valid,'Photutils')
    det = detected[brightness(image,valid,detected)>=2]
    raw = photometry(image,valid,w,det)[6]
    masked,_,_ = mask_sky(image,valid,det,raw[:,0])
    row = dict(x=pos[0],y=pos[1],dx=sep*direction[0],dy=sep*direction[1],
               sep_px=sep,sigma=sigma,flux=flux,truth_flux=ideal,legacy=len(assign(truth,det)))
    for name,f in [('ring',raw[:,0]),('masked',masked)]:
        keep = selected({6:np.column_stack([f,raw[:,1]])},RULE)
        row[name] = len(assign(truth,det[keep]))
    # Forced target measurement with neighbors supplied only by redetection.
    # Remove the matched target itself from the neighbor list.
    primary = assign(pos[None,:],det)
    neighbors = np.delete(det,primary[0],axis=0) if primary else det
    points = np.vstack([pos,neighbors])
    plain = photometry(image,valid,w,points)[6][:,0]
    revised,removed,fallback = mask_sky(image,valid,points,plain)
    row.update(forced_ring=plain[0],forced_masked=revised[0],
               excluded=int(removed[0]),fallback=bool(fallback[0]))
    return row


def summarize(t):
    out=[]
    for sep,q in t.groupby('sep_px'):
        a = ((q.forced_ring-q.truth_flux)/q.truth_flux).values
        b = ((q.forced_masked-q.truth_flux)/q.truth_flux).values
        diff = abs(b)-abs(a)
        samples = rng(SPEC['seed_stream'],int(sep),2).integers(0,len(q),(SPEC['draws'],len(q)))
        needed = 2 if sep else 1
        out.append(dict(sep_px=int(sep),n=len(q),ring_mae=abs(a).mean(),masked_mae=abs(b).mean(),
                        delta=diff.mean(),ci95=np.quantile(diff[samples].mean(1),[.025,.975]).tolist(),
                        affected=int((q.excluded>0).sum()),fallback=int(q.fallback.sum()),
                        **{m:int((q[m]==needed).sum()) for m in ['legacy','ring','masked']}))
    return out


def main():
    dev,_=inputs()
    images=[fits.getdata(p,memmap=True) for p in [tile,OUT/'mask.fits',IMAGE]]
    ref=cKDTree(pd.read_parquet(OUT/'reference.parquet')[['x','y']].values)
    hashes={p:digest(ROOT/p) for p in ['configs/flux_probe.json','src/flux_probe.py',
        'src/neighbor_sky.py','src/selection.py','src/development.py','src/filter_study.py',
        'results/selection_lock.json','results/splits.json','data/processed/mask.fits',
        'data/processed/reference.parquet']}
    lock=RES/'flux_benchmark.json'
    if lock.exists() and json.loads(lock.read_text())['hashes']!=hashes:
        raise ValueError('replay inputs changed')
    timings=[]
    for i in range(10):
        start=time.perf_counter()
        evaluate(scene(i,images,dev,ref,True),SPEC['separation_px'][i%5])
        timings.append(time.perf_counter()-start)
    estimate=np.mean(timings)*SPEC['fields']*len(SPEC['separation_px'])
    free=shutil.disk_usage(ROOT).free/1e9
    if not lock.exists():
        save(lock,dict(kind='SIMULATED',utc=now(),hashes=hashes,seconds=timings,
                       estimated_seconds=estimate,free_gb=free))
    print('ten trials',np.mean(timings),'projected',estimate,'free GB',free,flush=True)
    if estimate>SPEC['runtime_limit_s'] or free<SPEC['min_free_gb']:
        raise RuntimeError('benchmark budget exceeded')
    start=time.perf_counter()
    rows=[]
    for field in range(SPEC['fields']):
        x,y=dev[field]
        base=scene(field,images,dev,ref,False)
        for sep in SPEC['separation_px']:
            rows.append(dict(kind='SIMULATED',field=field,tile_x=x,tile_y=y,**evaluate(base,sep)))
    t=pd.DataFrame(rows)
    t.to_csv(RES/'flux_probe.csv',index=False)
    t.to_parquet(OUT/'flux_probe.parquet',index=False)
    save(RES/'flux_summary.json',summarize(t))
    print('seconds',time.perf_counter()-start)


if __name__=='__main__':
    main()
