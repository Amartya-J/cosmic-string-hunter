"""Recover the locations of the pilot's blank samples without using science flux."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .base import RES,OUT,rng,digest,save


def audit():
    lock=json.loads((RES/'selection_lock.json').read_text())
    mask=OUT/'mask.fits'
    ref=OUT/'reference.parquet'
    if any(digest(p)!=lock['inputs'][p.name] for p in (mask,ref)):
        raise ValueError('mask or catalog drift')
    xy=pd.read_parquet(ref)[['x','y']].values
    tree=cKDTree(xy)
    rows=[]
    m=fits.getdata(mask,memmap=True)
    for p in xy[::max(1,len(xy)//500)][:500]:
        pts=np.round(p+rng(12,len(rows),int(p[0])).uniform(-120,120,(20,2))).astype(int)
        for x,y in pts[tree.query(pts)[0]>35]:
            if min(x,y)<4 or x+4>=m.shape[1] or y+4>=m.shape[0] or not m[y-3:y+4,x-3:x+4].all():
                continue
            rows.append((x,y))
            break
    s=json.loads((RES/'splits.json').read_text())
    windows=dict(fit=s['dev'][:100],check=s['dev'][100:],calibration=s['cal'][:-80],
                 untouched=s['cal'][-80:],test=s['test'])
    counts={k:0 for k in windows}
    for x,y in rows:
        for k,group in windows.items():
            counts[k]+=int(any(u<=x<u+512 and v<=y<v+512 for u,v in group))
    return dict(total=len(rows),centers=counts,outside=len(rows)-sum(counts.values()))


if __name__=='__main__':
    save(RES/'review_noise.json',audit())
