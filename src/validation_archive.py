"""Fetch a bounded gzip prefix from ACS 069 and reconstruct only its first rows."""
import gzip, re, shutil, zlib, io
from concurrent.futures import ThreadPoolExecutor
from .archive import get, query, Table, fits, WCS
from .base import ROOT, RAW, RES, OUT, digest, now, log, seal, save, json

SPEC=json.loads((ROOT/'configs/validation_069.json').read_text())
V=OUT/'validation069'
RAWDIR=RAW/'validation069'
IMAGE=V/'strip.fits'
CAT=RAWDIR/'catalog.tbl'
STEP=16*1024**2

def part(i):
    lo=i*STEP
    hi=min((i+1)*STEP,SPEC['archive_bytes'])-1
    p=RAWDIR/f'part-{i:03}.bin'
    if not p.exists():
        tmp=p.with_suffix('.tmp')
        header=p.with_suffix('.headers')
        get(SPEC['url'],tmp,hi-lo+1,'--range',f'{lo}-{hi}','-D',str(header))
        if f'bytes {lo}-{hi}/{SPEC["archive_bytes"]}' not in header.read_text() or tmp.stat().st_size!=hi-lo+1:
            raise IOError('incomplete byte range')
        seal(tmp,p)
        header.unlink()
    if p.stat().st_size!=hi-lo+1:raise IOError('bad cached range')
    return p

def main():
    if shutil.disk_usage(ROOT).free<3e9:raise OSError('need 3 GB')
    if not SPEC['url'].endswith('/tiles/acs_I_030mas_069_sci.fits.gz') or SPEC['first_rows']!=8192:raise ValueError()
    V.mkdir(parents=True,exist_ok=True)
    RAWDIR.mkdir(parents=True,exist_ok=True)
    stream=zlib.decompressobj(31)
    files=[]
    first=stream.decompress(part(0).read_bytes())
    h=fits.Header.fromfile(io.BytesIO(first))
    assert h['BITPIX']==-32 and h['NAXIS1']==h['NAXIS2']==20480 and '_069_' in h['OBJECT']
    url=query(WCS(h,naxis=2))
    if not CAT.exists():
        tmp=CAT.with_suffix('.tmp')
        get(url,tmp,100000000)
        t=Table.read(tmp,format='ascii.ipac')
        if len(t)<30 or 'ra' not in t.colnames:raise ValueError('invalid cone')
        seal(tmp,CAT)
    total=SPEC['first_rows']*20480*4
    tmp=V/'strip.part'
    header_size=len(h.tostring())
    h['NAXIS2']=SPEC['first_rows']
    h['HISTORY']='First 8192 rows from IRSA tile 069, zero pixel offset'
    for k in ['CHECKSUM','DATASUM']:
        if k in h:del h[k]
    with tmp.open('wb') as f, ThreadPoolExecutor(4) as pool:
        f.write(h.tostring().encode('ascii'))
        left=total
        for low in range(0,56,4):
            for p in pool.map(part,range(low,min(low+4,56))):
                files.append(p)
                if left:
                    b=first[header_size:] if len(files)==1 else stream.decompress(p.read_bytes())
                    f.write(b[:left])
                    left-=min(left,len(b))
            log('strip',parts=len(files),bytes_remaining=left)
            if not left:break
        if left:raise IOError('truncated')
        f.write(bytes((-total)%2880))
    if IMAGE.exists():
        if digest(tmp)!=digest(IMAGE):raise IOError('strip drift')
        tmp.unlink()
    else:seal(tmp,IMAGE)
    manifest=dict(tile='069',url=SPEC['url'],catalog_url=url,download_checked_utc=now(),part_size=STEP,
                  consumed_prefix_bytes=sum(p.stat().st_size for p in files),
                  sha256={p.name:digest(p) for p in files+[CAT,IMAGE]})
    save(V/'manifest.json',manifest)
    log('ready',strip=IMAGE.name,parts=len(files))
if __name__=='__main__':main()
