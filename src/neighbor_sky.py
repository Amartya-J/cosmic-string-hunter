"""Isolate one background change on the 100 fitting windows of COSMOS ACS tile 066."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .selection import (OUT, RES, IMAGE, LOCK, U, V, RING, D2, N, SPEC, C, extract,
                        inputs, selected, measure, recovered, digest, tile, save, ROOT)

MODES = ('legacy','ring','masked')


def mask_sky(a, valid, det, flux, radius=6):
    # The sources are the original detector's centroids, independent of catalog positions.
    centers = np.rint(det).astype(int)
    tree = cKDTree(det)
    out = flux.copy()
    changed = np.zeros(len(out), dtype=int)
    fallback = np.zeros(len(out), dtype=bool)
    for i,(x,y) in enumerate(centers):
        others = [j for j in tree.query_ball_point([x,y],12+radius) if j != i]
        if not others or not np.isfinite(flux[i]):
            continue
        u,v = x+U,y+V
        ring = RING & valid[v,u]
        clear = ring.copy()
        for j in others:
            cx,cy = det[j]
            clear &= (u-cx)**2 + (v-cy)**2 > radius**2
        changed[i] = ring.sum()-clear.sum()
        if clear.sum() < 60:
            fallback[i] = True
        elif changed[i]:
            patch = a[v,u].astype(float)
            out[i] += (np.median(patch[ring])-np.median(patch[clear]))*(D2<=radius**2).sum()
    return out,changed,fallback


def groups(pairs):
    out = []
    for name,sub in [('all',pairs),('below_0.6',pairs[pairs.arcsec<.6]),
                     ('at_least_0.6',pairs[pairs.arcsec>=.6])]:
        out.append(dict(bin=name, n=len(sub), **{m:int(sub[m].sum()) for m in MODES},
                        gained=int((sub.masked & ~sub.ring).sum()),
                        lost=int((sub.ring & ~sub.masked).sum())))
    return out


def main():
    dev,delta = inputs()
    lock = json.loads(LOCK.read_text())
    if digest(ROOT/'src/selection.py') != lock['code']:
        raise ValueError('selection changed')
    rule = lock['rule']
    if rule['radius']!=6 or SPEC['fit']!=100:
        raise ValueError('wrong experiment')
    im,mask,w = [fits.getdata(p,memmap=True) for p in (tile,OUT/'mask.fits',IMAGE)]
    baseline = pd.read_csv(RES/'filter_study.csv').query("method=='Photutils' and cut==2")
    clean,ref = [pd.read_parquet(OUT/name) for name in ('clean.parquet','reference.parquet')]
    tables = clean,ref,baseline.set_index('field')
    counts,pairs,trace = [],[],[]
    for f in extract(range(100),dev,(im,mask,w),tables):
        i,x,y = (f['meta'][k] for k in ('field','x','y'))
        s = np.s_[y:y+N,x:x+N]
        good = (mask[s]>0)&np.isfinite(im[s])&np.isfinite(w[s])&(w[s]>0)
        legacy = f['legacy'] >= 2
        det = f['det'][legacy]
        photo = f['photo'][6][legacy]
        orig = selected({6:photo},rule)
        new,removed,fallback = mask_sky(im[s],good,det,photo[:,0])
        altered = selected({6:np.column_stack([new,photo[:,1]])},rule)
        samples = dict(legacy=det,ring=det[orig],masked=det[altered])
        xy = f['xy']
        found = {}
        for mode,pts in samples.items():
            found[mode] = recovered(xy,pts)
            counts.append(dict(field=i,x=x,y=y,mode=mode,**measure(pts,f['full'],xy)))
        for j,k in sorted(cKDTree(xy).query_pairs(1.6/C['scale'])):
            sep = np.linalg.norm(xy[j]-xy[k])*C['scale']
            if sep >= .2:
                pairs.append(dict(field=i,arcsec=sep,x1=x+xy[j,0],y1=y+xy[j,1],
                                  x2=x+xy[k,0],y2=y+xy[k,1],
                                  **{m:(j,k) in found[m] for m in MODES}))
        for j in np.where(removed>0)[0]:
            trace.append(dict(field=i,x=x+det[j,0],y=y+det[j,1],removed=removed[j],
                              fallback=fallback[j],flux=photo[j,0],revised_flux=new[j],
                              ring=orig[j],masked=altered[j]))
    t,p,r = map(pd.DataFrame,(counts,pairs,trace))
    summary = t.groupby('mode')[['selected','matched','detections','close','both','unmatched']].sum()
    if summary.loc['ring'].tolist()!=[544,439,2587,58,35,1597]:
        raise ValueError('failed frozen replay')
    for frame,name in [(t,'windows'),(p,'pairs'),(r,'affected')]:
        frame.to_csv(RES/f'neighbor_{name}.csv',index=False)
    report = dict(tile='066',role='fit only',fields=100,affected=len(r),fallback=int(r.fallback.sum()),
                  added=int((~r.ring&r.masked).sum()),removed=int((r.ring&~r.masked).sum()),
                  counts=summary.to_dict('index'),pairs=groups(p))
    save(RES/'neighbor_sky.json',report)
    print(report)


if __name__=='__main__':
    main()
