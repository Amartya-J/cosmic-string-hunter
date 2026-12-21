"""Fetch only the indexed 066 science plane and circumscribing catalog cone."""
import gzip,shutil,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from urllib.parse import urlencode
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from .base import *

tile=RAW/'066.fits'
cat=RAW/'066.tbl'
gz=RAW/'066.fits.gz'
def get(url,dest,limit,*args):
    subprocess.run(['curl','-fsSL','--max-time','150','--retry','2','--max-filesize',str(limit),*args,url,'-o',str(dest)],check=True)
def chunk(lo):
    hi=min(lo+step,C['bytes'])-1
    dest=RAW/f'{lo}.chunk'
    hdr=dest.with_suffix('.hdr')
    expected=f'bytes {lo}-{hi}/{C["bytes"]}'
    if dest.exists() and dest.stat().st_size==hi-lo+1 and hdr.exists() and expected in hdr.read_text(): return dest
    get(C['url'],dest,hi-lo+1,'--range',f'{lo}-{hi}','-D',str(hdr))
    if expected not in hdr.read_text() or dest.stat().st_size!=hi-lo+1: raise IOError(expected)
    log('range',lo=lo,hi=hi)
    return dest
step=16*1024**2
def query(w):
    center=w.pixel_to_world(10239.5,10239.5)
    corner=w.pixel_to_world([-.5,-.5,20479.5,20479.5],[-.5,20479.5,-.5,20479.5])
    radius=int(np.ceil(center.separation(corner).arcsec.max()+C['margin_arcsec']))
    return C['gator']+'?'+urlencode(dict(catalog=C['catalog'],spatial='Cone',objstr=f'{center.ra.deg:.9f} {center.dec.deg:+.9f}',radius=radius,radunits='arcsec',outfmt=1,selcols='ra,dec,mag_auto,magerr_auto,flux_radius,flags,mu_class'))
def record(file,url):
    path=ROOT/'configs/run_config.yaml'
    cfg=config()
    data=cfg.setdefault('inputs',{})
    sha=digest(file)
    if file==cat:
        # Gator includes a timestamp and job path. Verify scientific rows separately.
        body=hashlib.sha256(b'\n'.join(b for b in file.read_bytes().splitlines() if not b.startswith(b'\\'))).hexdigest()
        if file.name in data:
            old=data[file.name]
            if old['sha256']!=sha:
                if old.get('body_sha256')!=body: raise ValueError('catalog rows changed')
                old.update(sha256=sha,download_utc=now())
            old['body_sha256']=body
        else: data[file.name]=dict(url=url,sha256=sha,download_utc=now(),body_sha256=body)
    if file.name in data and data[file.name]['sha256']!=sha: raise ValueError('checksum changed')
    data.setdefault(file.name,dict(url=url,sha256=sha,download_utc=now()))
    path.write_text(yaml.safe_dump(cfg,sort_keys=False))
def main():
    if C['tile']!='066' or not C['url'].endswith('/tiles/acs_I_030mas_066_sci.fits.gz') or C['bytes']>2e9: raise ValueError()
    RAW.mkdir(parents=True,exist_ok=True)
    if shutil.disk_usage(RAW).free<6e9: raise OSError('reserve 6 GB for single tile')
    if not gz.exists():
        with ThreadPoolExecutor(4) as pool:
            chunks=list(pool.map(chunk,range(0,C['bytes'],step)))
        tmp=gz.with_suffix('.part')
        with tmp.open('wb') as f:
            for p in chunks:
                with p.open('rb') as g: shutil.copyfileobj(g,f)
        seal(tmp,gz)
        for p in chunks:
            p.unlink()
            p.with_suffix('.hdr').unlink()
    record(gz,C['url'])
    if not tile.exists():
        tmp=tile.with_suffix('.part')
        with gzip.open(gz) as g,tmp.open('wb') as f:
            while b:=g.read(2**20):
                if f.tell()+len(b)>2e9: raise ValueError('unexpected size')
                f.write(b)
        if fits.getdata(tmp,memmap=True).shape!=(20480,20480): raise ValueError()
        seal(tmp,tile)
    record(tile,C['url'])
    url=query(WCS(fits.getheader(tile),naxis=2))
    if not cat.exists():
        tmp=cat.with_suffix('.part')
        get(url,tmp,100000000)
        table=Table.read(tmp,format='ascii.ipac')
        if len(table)<30 or 'ra' not in table.colnames: raise ValueError(url)
        seal(tmp,cat)
    record(cat,url)
