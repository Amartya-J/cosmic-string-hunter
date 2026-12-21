"""Development only. Freeze an empirical aperture rule before checking other windows."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from .development import sources,measure,local,RES,OUT,N,tile,save,log,digest

def brightness(a,m,xy):
    """7 by 7 local excess in blank-aperture units, no discovery interpretation."""
    v,u=np.mgrid[-11:12,-11:12]
    ring=(u*u+v*v>=64)&(u*u+v*v<=121)
    aperture=(abs(u)<=3)&(abs(v)<=3)
    unit=json.loads((RES/'ingest.json').read_text())['noise']['sum_sigma']
    scores=[]
    for x,y in np.rint(xy).astype(int):
        stamp=a[y-11:y+12,x-11:x+12].astype(float)
        valid=m[y-11:y+12,x-11:x+12].astype(bool)&np.isfinite(stamp)
        sky=stamp[valid&ring]
        scores.append((stamp[aperture].sum()-49*np.median(sky))/unit if len(sky)>=60 and valid[aperture].all() else -np.inf)
    return np.asarray(scores)

def choose(data):
    sums=data.groupby('cut')[['reference','detections','archive_matches','selected','matched','both']].sum()
    sums['f1']=2*sums.archive_matches/(sums.reference+sums.detections)
    sums['eligible']=(sums.matched>=.8*sums.selected)&(sums.both>=.9*sums.loc[0,'both'])
    if not sums.eligible.any():raise ValueError('no eligible threshold')
    return float(sums.loc[sums.eligible,'f1'].idxmax()),sums

def main():
    if digest(RES/'splits.json')!=json.loads((RES/'lock.json').read_text())['splits']:raise ValueError()
    dev=json.loads((RES/'splits.json').read_text())['dev']
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    clean=pd.read_parquet(OUT/'clean.parquet')
    ref=pd.read_parquet(OUT/'reference.parquet')
    raw=pd.read_parquet(OUT/'dev_sources.parquet')
    results=[]
    positions=[]
    for i,(x,y) in enumerate(dev):
        if i==100:
            best,sums=choose(pd.DataFrame(results))
            sums.to_csv(RES/'cut_selection.csv')
            spec=dict(cut=best,split=digest(RES/'splits.json'),fit_windows=100,
                      check_windows=len(dev)-100,code=digest(__import__('pathlib').Path(__file__)))
            path=RES/'filter_lock.json'
            if path.exists() and json.loads(path.read_text())!=spec:raise ValueError('filter lock drift')
            save(path,spec)
            log('freeze-filter',cut=best)
        a=im[y:y+N,x:x+N]
        m=mask[y:y+N,x:x+N]
        full,good=local(ref,x,y),local(clean,x,y)
        if i<100:
            xy=raw[(raw.field==i)&(raw.method=='Photutils')][['fits_x','fits_y']].values-[x,y]
            cuts=[0,1,1.5,2,2.5,3,3.5,4,4.5,5,6,7,8,10]
        else:
            xy=sources(a,m,'Photutils')
            cuts=[0,best] if best else [0]
            baseline=sources(a,m,'Peaks')
            results.append(dict(field=i,x=x,y=y,method='Peaks',cut=0,**measure(baseline,full,good)))
            positions.extend((i,'Peaks',x+u,y+v,True) for u,v in baseline)
        scores=brightness(a,m,xy)
        if i>=100:
            positions.extend((i,'Photutils',x+u,y+v,bool(val>=best or not best)) for (u,v),val in zip(xy,scores))
        for cut in cuts:
            detected=xy[scores>=cut] if cut else xy
            results.append(dict(field=i,x=x,y=y,method='Photutils',cut=cut,**measure(detected,full,good)))
        if i%50==0:log('filter-dev',field=i)
    df=pd.DataFrame(results)
    df['stage']=np.where(df.field<100,'fit','check')
    df['role']='dev'
    df['kind']='OBSERVED'
    df.to_csv(RES/'filter_study.csv',index=False)
    df.to_parquet(OUT/'filter_study.parquet',index=False)
    pd.DataFrame(positions,columns=['field','method','fits_x','fits_y','kept']).to_parquet(OUT/'filter_sources.parquet',index=False)
    test=df[df.field>=100]
    tab=test.groupby(['method','cut'])[['detections','reference','selected','matched','archive_matches','unmatched','close','both','one','missing']].sum()
    tab['f1']=2*tab.archive_matches/(tab.reference+tab.detections)
    tab['recall']=tab.matched/tab.selected
    tab['matched_fraction']=tab.matched/tab.detections
    tab.to_csv(RES/'filter_counts.csv')
    print(tab.to_string())
if __name__=='__main__':main()
