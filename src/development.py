"""Post-pilot, development-only comparison of alternative source extractors."""
import json, time, warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.utils.exceptions import AstropyWarning
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree, distance
import sep
from photutils.segmentation import detect_sources, deblend_sources
from .base import RES,OUT,C,save,log,digest
from .fields import N,detect,tile,robust

def sources(im,mask,method):
    if method=='Peaks':
        return detect(im,mask)
    good=np.isfinite(im)&(mask>0)
    if not good.any():
        return np.empty((0,2))
    b=np.where(good,im,0).astype(np.float32,order='C')
    if method=='SEP':
        bg=sep.Background(b,mask=~good,bw=64,bh=64,fw=3,fh=3)
        objs=sep.extract(b-bg.back(),1.6,err=bg.rms(),mask=~good,minarea=12,
                         deblend_nthresh=32,deblend_cont=.005,clean=True)
        xy=np.column_stack([objs['x'],objs['y']])
    elif method=='Photutils':
        smooth=ndi.gaussian_filter(b,1.3)
        vals=smooth[good]
        signal=smooth-np.median(vals)
        threshold=3*robust(vals)
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='No sources were found.*',category=AstropyWarning)
            seg=detect_sources(signal,threshold,n_pixels=10,mask=~good)
        if seg is None:return np.empty((0,2))
        seg=deblend_sources(signal,seg,n_pixels=10,n_levels=32,contrast=.005,progress_bar=False)
        xy=np.array(ndi.center_of_mass(np.maximum(signal,0),seg.data,seg.labels))[:,::-1]
    else:raise ValueError(method)
    valid=ndi.minimum_filter(good,size=9)
    return np.asarray([(x,y) for x,y in xy if min(x,y,N-1-x,N-1-y)>=12
                       and valid[round(y),round(x)]]).reshape(-1,2)

def assign(truth,xy,r=3):
    """Maximize match cardinality first. Then minimize total centroid error."""
    d=distance.cdist(truth,xy)
    penalty=(min(d.shape)+1)*(r+1)
    i,j=linear_sum_assignment(np.where(d<=r,d,penalty))
    return {int(u):int(v) for u,v in zip(i,j) if d[u,v]<=r}

def local(t,x,y):
    return t[t.x.between(x+12,x+N-13)&t.y.between(y+12,y+N-13)][['x','y']].to_numpy()-[x,y]

def measure(xy,allpos,clean):
    matched=assign(clean,xy)
    allmatch=assign(allpos,xy)
    close=[(i,j) for i,j in cKDTree(clean).query_pairs(1.6/C['scale'])
           if np.linalg.norm(clean[i]-clean[j])*C['scale']>=.2]
    return dict(detections=len(xy),reference=len(allpos),selected=len(clean),
                matched=len(matched),archive_matches=len(allmatch),unmatched=len(xy)-len(allmatch),
                close=len(close),both=sum(i in matched and j in matched for i,j in close),
                one=sum((i in matched) != (j in matched) for i,j in close),
                missing=sum(i not in matched and j not in matched for i,j in close))

def main():
    groups=json.loads((RES/'splits.json').read_text())
    if digest(RES/'splits.json')!=json.loads((RES/'lock.json').read_text())['splits']:
        raise ValueError('frozen partition changed')
    fields=groups['dev'][:100]
    if len(fields)!=100 or any(x+N>6700 for x,y in fields):raise ValueError('wrong split')
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    clean=pd.read_parquet(OUT/'clean.parquet')
    original=pd.read_parquet(OUT/'reference.parquet')
    rows=[]
    positions=[]
    for i,(x,y) in enumerate(fields):
        a=im[y:y+N,x:x+N]
        m=mask[y:y+N,x:x+N]
        allpos,good=local(original,x,y),local(clean,x,y)
        for method in ['Peaks','SEP','Photutils']:
            start=time.perf_counter()
            xy=sources(a,m,method)
            elapsed=time.perf_counter()-start
            metrics=measure(xy,allpos,good)
            rows.append(dict(kind='OBSERVED',role='dev',field=i,x=x,y=y,method=method,
                             seconds=elapsed,**metrics))
            positions.extend((i,method,x+u,y+v) for u,v in xy)
        if i%20==0:log('dev',index=i)
    df=pd.DataFrame(rows)
    df.to_csv(RES/'development.csv',index=False)
    df.to_parquet(OUT/'development.parquet',index=False)
    pd.DataFrame(positions,columns=['field','method','fits_x','fits_y']).to_parquet(OUT/'dev_sources.parquet',index=False)
    total=df.groupby('method')[['detections','reference','selected','matched','archive_matches','unmatched',
                                'close','both','one','missing','seconds']].sum()
    total['recall_clean']=total.matched/total.selected
    total['fraction_clean']=total.matched/total.detections
    total['fraction_archive']=total.archive_matches/total.detections
    total['p95_count']=df.groupby('method').detections.quantile(.95)
    total['maximum']=df.groupby('method').detections.max()
    save(RES/'development.json',total.to_dict(orient='index'))
    print(total.to_string())
if __name__=='__main__':main()
