"""Trace each lost pair to the original assigned centroids, using the frozen rule."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.spatial import cKDTree
from .selection import (C, N, OUT, RES, IMAGE, LOCK, D2, RING, U, V, assign, inputs,
                        photometry, selected, tile)


def trace():
    dev,_ = inputs()
    rule = json.loads(LOCK.read_text())['rule']
    prior = pd.read_parquet(OUT/'filter_sources.parquet')
    clean = pd.read_parquet(OUT/'clean.parquet')
    im,mask,weight = [fits.getdata(p,memmap=True) for p in (tile,OUT/'mask.fits',IMAGE)]
    records = []
    for f in pd.read_csv(RES/'selection_check.csv').itertuples():
        if (f.field not in range(100,293) or dev[f.field] != [f.x,f.y] or f.masked != 0):
            raise ValueError('cached positions require matching windows and unchanged coverage')
        if f.close == 0:
            continue
        x,y = f.x,f.y
        field = np.s_[y:y+N,x:x+N]
        a,w = im[field],weight[field]
        good = (mask[field]>0) & np.isfinite(w) & (w>0)
        cat = clean[clean.x.between(x+12,x+N-13) & clean.y.between(y+12,y+N-13)].reset_index(drop=True)
        xy = cat[['x','y']].values-[x,y]
        p = prior[(prior.field==f.field)&(prior.method=='Photutils')&prior.kept]
        det = p[['fits_x','fits_y']].values-[x,y]
        photo = photometry(a,good,w,det)
        keep = selected(photo,rule)
        flux,scale = photo[rule['radius']].T
        old,new = assign(xy,det),assign(xy,det[keep])
        if keep.sum()!=f.detections or len(new)!=f.matched or len(old)!=f.base_matched:
            raise ValueError('cached centroid mismatch')
        window_median = np.median(a[good])
        for i,j in sorted(cKDTree(xy).query_pairs(1.6/C['scale'])):
            sep = np.linalg.norm(xy[i]-xy[j])*C['scale']
            if sep < .2:
                continue
            row = dict(field=f.field,sep_arcsec=sep,old=int(i in old)+int(j in old),
                       new=int(i in new)+int(j in new))
            for k,index in enumerate([i,j],1):
                for name in ('id','ra','dec','mag_auto'):
                    row[f'{name}{k}'] = cat.at[index,name]
                reason = 'no baseline match'
                if index in old:
                    q = old[index]
                    row[f'flux{k}'] = flux[q]
                    row[f'noise{k}'] = scale[q]*rule['noise']
                    # Descriptive sensitivity check only. No alternate selection or rematching.
                    cx,cy = np.rint(det[q]).astype(int)
                    patch = a[cy+V,cx+U].astype(float)
                    annulus = RING & good[cy+V,cx+U]
                    disc = D2 <= rule['radius']**2
                    row[f'annulus_sky{k}'] = np.median(patch[annulus]) if annulus.any() else np.nan
                    row[f'window_sky{k}'] = float(window_median)
                    row[f'window_flux{k}'] = patch[disc].sum()-disc.sum()*float(window_median)
                    reason = 'kept'
                    if not np.isfinite(flux[q]):
                        reason = 'incomplete aperture'
                    elif flux[q] < rule['fraction']*rule['flux26']:
                        reason = 'flux'
                    elif not keep[q]:
                        reason = 'noise'
                row[f'baseline_centroid{k}'] = reason
            records.append(row)
    return pd.DataFrame(records)


if __name__=='__main__':
    trace().to_csv(RES/'selection_pairs.csv',index=False)
