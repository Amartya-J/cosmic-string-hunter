"""Independent sky check of the frozen 066 detector. No path threshold calibration."""
import json,shutil,time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from .base import ROOT,RES,C,digest,save,log,rng
from .validation_archive import SPEC,IMAGE,CAT,V,RAWDIR
from .ingest import alignment,noise,mask_image,unique
from .development import sources,measure,local,assign,N
from .filter_study import brightness

def check_lock():
    lock=json.loads((RES/'filter_lock.json').read_text())
    assert lock['code']==digest(ROOT/'src/filter_study.py')
    assert lock['cut']==SPEC['selection_cut']==2
    assert SPEC['noise_unit_from_066']==json.loads((RES/'ingest.json').read_text())['noise']['sum_sigma']
    assert SPEC['pair_arcsec']==[.2,1.6] and SPEC['match_radius_pixels']==3
    hashes=json.loads((ROOT/'configs/validation_code.json').read_text())
    if any(digest(ROOT/p)!=v for p,v in hashes.items()):raise ValueError('frozen detector drift')

def separated(w):
    # Compare enclosing cones. Use the full 069 tile as an upper bound for its strip.
    center=w.pixel_to_world(10239.5,10239.5)
    original=SkyCoord(*SPEC['original_center'],unit='deg',frame='fk5')
    sep=center.separation(original).arcsec
    radius=SPEC['original_catalog_radius_arcsec']
    corners=w.pixel_to_world([-.5,20479.5,-.5,20479.5],[-.5,-.5,20479.5,20479.5])
    if center.separation(corners).arcsec.max()+5>radius or sep<=2*radius+5:
        raise ValueError('overlap or insufficient margin')
    return float(sep)

def windows(m):
    step=N+SPEC['min_gap_pixels']
    eligible=[]
    for y in range(32,m.shape[0]-N+1,step):
        for x in range(32,m.shape[1]-N+1,step):
            if m[y:y+N,x:x+N].mean()>=SPEC['minimum_usable']:eligible.append([x,y])
    picked=rng(SPEC['seed_stream']).permutation(eligible)[:SPEC['max_windows']]
    if len(picked)<30 or cKDTree(picked).query_pairs(step-1,p=np.inf):raise ValueError('bad sampling')
    return picked

def interval(df):
    """Resample paired numerator and denominator counts by spatial group."""
    a=df[df.method=='Peaks'].sort_values('field').reset_index(drop=True)
    b=df[df.method=='Filtered'].sort_values('field').reset_index(drop=True)
    if not a[['field','x','y','selected','close']].equals(b[['field','x','y','selected','close']]):raise ValueError('unpaired')
    units=pd.DataFrame(dict(both=b.both-a.both,pairs=a.close,matched=b.matched-a.matched,
                            selected=a.selected,unmatched=b.unmatched-a.unmatched,n=1))
    output={}
    for idx,key in enumerate(['windows','spatial_blocks']):
        step=4*(N+SPEC['min_gap_pixels'])
        matrix=units if idx==0 else units.groupby([(a.x-32)//step,(a.y-32)//step]).sum()
        z=matrix.values
        samples=rng(8069,idx+1).integers(0,len(z),(4000,len(z)))
        counts=np.vstack([z.sum(0),z[samples].sum(1)])
        out={'groups':len(z)}
        for i,name in enumerate(['both_fraction','selected_recall','unmatched_per_window']):
            val=np.divide(counts[:,2*i],counts[:,2*i+1],out=np.full(len(counts),np.nan),where=counts[:,2*i+1]>0)
            out[name]=dict(delta=val[0],ci95=np.nanquantile(val[1:],[.025,.975]).tolist())
        output[key]=out
    return output

def summarize(df):
    result={}
    for k,t in df.groupby('method'):
        s=t[['detections','reference','selected','archive_matches','matched','close','both','one','missing','unmatched']].sum().to_dict()
        s.update(recall=s['matched']/s['selected'],fraction=s['matched']/s['detections'],
                 paired=s['both']/s['close'],f1=2*s['archive_matches']/(s['reference']+s['detections']))
        s['gate_pass']=bool(min(s['recall'],s['fraction'])>=.8)
        result[k]=s
    return result

def main():
    check_lock()
    metadata=json.loads((V/'manifest.json').read_text())
    for name,sha in metadata['sha256'].items():
        if digest(IMAGE if name==IMAGE.name else RAWDIR/name)!=sha:raise IOError(name)
    im,h=fits.getdata(IMAGE,header=True,memmap=True)
    w=WCS(h,naxis=2)
    separation=separated(w)
    reference=Table.read(CAT,format='ascii.ipac').to_pandas().rename(columns={'flags':'flags_col'})
    reference['id']=reference.index
    reference['x'],reference['y']=w.all_world2pix(reference.ra,reference.dec,0)
    t=unique(reference)
    t=t[t.x.between(20,im.shape[1]-21)&t.y.between(20,im.shape[0]-21)]
    reg=alignment(im,t,V)
    m=mask_image(im,t)
    fits.writeto(V/'mask.fits',m,w.to_header(),overwrite=True)
    usable=m[t.y.round().astype(int),t.x.round().astype(int)]>0
    clean=t[usable&(t.flags_col==0)&(t.mu_class==1)&t.mag_auto.between(18,26)&t.flux_radius.between(2,25)&t.magerr_auto.between(0,.2)]
    t.to_parquet(V/'reference.parquet',index=False)
    clean.to_parquet(V/'clean.parquet',index=False)
    blank,n=noise(im,m,t[['x','y']].values)
    blank.to_parquet(V/'blank.parquet',index=False)
    fields=windows(m)
    save(V/'fields.json',fields)
    log('validation-start',windows=len(fields),selected=len(clean),separation=separation)
    records=[]
    rows=[]
    for i,(x,y) in enumerate(fields):
        p=V/f'check-{i:03}.json'
        if not p.exists():
            start=time.monotonic()
            a=im[y:y+N,x:x+N]
            mask=m[y:y+N,x:x+N]
            full,good=local(t,x,y),local(clean,x,y)
            peaks=sources(a,mask,'Peaks')
            xy=sources(a,mask,'Photutils')
            keep=brightness(a,mask,xy)>=SPEC['selection_cut']
            samples={'Peaks':peaks,'Photutils':xy,'Filtered':xy[keep]}
            group=[]
            for name,points in samples.items():
                group.append(dict(method=name,field=i,x=x,y=y,area_arcmin2=mask.sum()*.03**2/3600,**measure(points,full,good)))
            save(p,dict(rows=group,xy=samples,seconds=time.monotonic()-start,strip=metadata['sha256'][IMAGE.name],catalog=metadata['sha256'][CAT.name]))
        z=json.loads(p.read_text())
        if (z['rows'][0]['x'],z['rows'][0]['y'])!=(x,y) or z['strip']!=metadata['sha256'][IMAGE.name] or z['catalog']!=metadata['sha256'][CAT.name]:raise ValueError('shard drift')
        rows.extend(z['rows'])
        for method,points in z['xy'].items():
            records.extend((i,method,x+u,y+v) for u,v in points)
        if i%40==0:log('validation',field=i)
    positions=pd.DataFrame(records,columns=['field','method','x','y'])
    positions['ra'],positions['dec']=w.all_pix2world(positions.x,positions.y,0)
    positions['tile']='069'
    positions.to_parquet(V/'positions.parquet',index=False)
    df=pd.DataFrame(rows)
    df['kind']='OBSERVED'
    df['tile']='069'
    df.to_parquet(V/'counts.parquet',index=False)
    df.to_csv(RES/'validation_069.csv',index=False)
    report=dict(tile='069',kind='OBSERVED',role='external detector validation',rows=im.shape[0],
                center_distance_arcsec=separation,cone_gap_arcsec=separation-882,registration=reg,
                reference_in_strip=len(t),selected_in_strip=len(clean),noise=n,fields=len(fields),
                area_arcmin2=df[df.method=='Peaks'].area_arcmin2.sum(),counts=summarize(df),paired=interval(df))
    save(RES/'validation_069.json',report)
    shutil.copyfile(V/'manifest.json',RES/'archive_069.json')
    shutil.copyfile(V/'registration.csv',RES/'registration_069.csv')
    log('validation-complete',fields=len(fields))
if __name__=='__main__':main()
