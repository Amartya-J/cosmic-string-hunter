"""Fill COSMOS2020 coverage for the fixed 544-object fit sample. No score access."""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from urllib.parse import urlencode
import subprocess
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS
if __package__:
    from . import fetch
    from .counterparts import resolve
else:
    import fetch
    from counterparts import resolve

ROOT = fetch.ROOT.parent
LOCK = fetch.ROOT/'supplement.json'
CAT = 'cosmos2020c'
# Selected by uncovered coordinates, never by brightness, matches or detector results.
CENTERS = [(3350,14100),(3350,5900),(3350,8300),(3350,16900),(2200,2100),
           (4500,1300),(5600,19100),(3350,14700),(3350,4900),(3350,12100),
           (2200,18300),(3350,8900),(2850,2900),(1000,500)]


def query(w, x, y):
    ra,dec = w.pixel_to_world_values(x,y)
    radius = round(min(x,6700-x,y,20480-y)*.03-1,2)
    params = dict(fetch.CONE,objstr=f'{ra:.8f} {dec:+.8f}',radius=radius)
    url = fetch.HOST+'/cgi-bin/Gator/nph-query?'+urlencode(
        dict(catalog=CAT,**params,selcols=fetch.QUERY[CAT]))
    return dict(x=x,y=y,ra=ra.item(),dec=dec.item(),radius=radius,url=url)


def download(item, offline=False):
    name,entry=item
    fetch.SOURCES[name]=entry['url']
    fetch.COLUMNS[name]=fetch.QUERY[CAT]
    if 'body_sha256' in entry:
        fetch.retrieve(name,offline,entry)
        return entry
    if offline:
        raise ValueError('missing hash')
    path=fetch.CACHE/name
    if not path.exists():
        tmp=path.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','-fsSL','--max-filesize','4000000',
                        '--max-time','90','--retry','2','-o',str(tmp),entry['url']],check=True)
        fetch.metadata(tmp,name)
        tmp.chmod(0o444)
        tmp.rename(path)
    return dict(**{**entry,**fetch.metadata(path,name)},retrieved_utc=datetime.now(timezone.utc).isoformat())


def screen(entries):
    t=pd.read_csv(ROOT/'results/fit_counterparts.csv',dtype={'cosmos2020c':str})
    t=t.loc[t.cone=='outside',['id','field','ra','dec']].copy()
    if len(t)!=149 or (t.field>=100).any():
        raise ValueError('sample drift')
    t['margin']=-1.
    t['status']='outside'
    ref=pd.read_parquet(ROOT/'data/processed/reference.parquet')
    acs=SkyCoord(ref.ra.values*u.deg,ref.dec.values*u.deg)
    pos=SkyCoord(t.ra.values*u.deg,t.dec.values*u.deg)
    ix,err,_=pos.match_to_catalog_sky(acs)
    if err.arcsec.max()>.01 or not np.array_equal(ref.id.values[ix],t.id.values):
        raise ValueError('galaxy identity drift')
    for name,e in entries.items():
        src=Table.read(fetch.CACHE/name,format='ascii.ipac')
        other=SkyCoord(np.asarray(src['ra'])*u.deg,np.asarray(src['dec'])*u.deg)
        tags=resolve(acs,other)[ix]
        margin=e['radius']-pos.separation(SkyCoord(e['ra'],e['dec'],unit='deg')).arcsec
        for n,i in enumerate(t.index):
            if margin[n]<1:
                continue
            tag=tags[n]
            status='unique' if isinstance(tag,int) else tag
            if t.at[i,'status'] not in ('outside',status):
                raise ValueError('inconsistent overlapping cones')
            if t.at[i,'margin']>=margin[n]:
                continue
            t.loc[i,['status','margin','file','row']]=[status,margin[n],name,str(tag)]
            if status=='unique':
                t.loc[i,['match_ra','match_dec','distance_arcsec']]=[
                    other[tag].ra.deg,other[tag].dec.deg,pos[n].separation(other[tag]).arcsec]
    if (t.status=='outside').any() or t[t.status=='unique'].duplicated(['match_ra','match_dec']).any():
        raise ValueError('incomplete or duplicate coverage')
    return t


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--offline',action='store_true')
    args=parser.parse_args()
    fetch.CACHE.mkdir(exist_ok=True)
    if LOCK.exists():
        entries=json.loads(LOCK.read_text())
    else:
        if args.offline:
            raise FileNotFoundError(LOCK)
        w=WCS(fits.getheader(ROOT/'data/raw/066.fits'),naxis=2)
        entries={f'gap{i:02d}.tbl':query(w,*p) for i,p in enumerate(CENTERS)}
    with ThreadPoolExecutor(3) as pool:
        verified=dict(zip(entries,pool.map(lambda item:download(item,args.offline),entries.items())))
    t=screen(verified)
    if not LOCK.exists():
        LOCK.write_text(json.dumps(verified,indent=2)+'\n')
    t.to_csv(ROOT/'results/fit_supplement.csv',index=False)
    print(t.status.value_counts())


if __name__=='__main__':
    main()
