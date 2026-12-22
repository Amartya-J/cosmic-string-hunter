"""Bounded prefix retrieval of the 089 science and weight images. No search."""
import io
import json
import shutil
import zlib
from concurrent.futures import ThreadPoolExecutor
import hashlib
from .archive import get,query,fits,WCS,Table
from .base import ROOT,RAW,RES,digest,save,seal,now,C

SPEC=json.loads((ROOT/'configs/components.json').read_text())['fresh']
HERE=RAW/'089'
STEP=16*1024**2


def part(job):
    kind,url,i=job
    p=HERE/f'{kind}{i:03}.bin'
    lo=i*STEP
    hi=lo+STEP-1
    if not p.exists():
        t=p.with_suffix('.part')
        h=p.with_suffix('.hdr')
        get(url,t,STEP,'--range',f'{lo}-{hi}','-D',str(h))
        if f'bytes {lo}-{hi}/{SPEC["bytes"][kind]}' not in h.read_text() or t.stat().st_size!=STEP:
            raise IOError('incomplete byte range')
        seal(t,p)
        h.unlink()
    if p.stat().st_size!=STEP:
        raise IOError('size drift')
    return p


def strip(kind):
    url=C['url'].replace('_066_sci.',f'_089_{kind}.')
    gz=zlib.decompressobj(31)
    out=HERE/(kind+'.fits')
    tmp=out.with_suffix('.tmp')
    need=SPEC['rows']*20480*4
    hashes={}
    with ThreadPoolExecutor(5) as pool,tmp.open('wb') as f:
        for i in range(0,70,5):
            jobs=[(kind,url,j) for j in range(i,i+5)]
            for p in pool.map(part,jobs):
                hashes[p.name]=digest(p)
                if not need:
                    continue
                b=gz.decompress(p.read_bytes())
                if len(hashes)==1:
                    h=fits.Header.fromfile(io.BytesIO(b))
                    if (h['BITPIX'],h['NAXIS1'],h['NAXIS2'])!=(-32,20480,20480):
                        raise ValueError('image header')
                    b=b[len(h.tostring()):]
                    h['NAXIS2']=SPEC['rows']
                    for k in ('CHECKSUM','DATASUM'):
                        h.remove(k,ignore_missing=True)
                    h['HISTORY']='089 prefix, same pixel origin'
                    f.write(h.tostring().encode('ascii'))
                f.write(b[:need])
                need-=min(need,len(b))
            print(kind,len(hashes),need,flush=True)
            if not need:
                break
        if need:
            raise ValueError('short prefix')
        f.write(bytes((-f.tell())%2880))
    if out.exists():
        if digest(out)!=digest(tmp):
            raise ValueError('strip drift')
        tmp.unlink()
    else:
        seal(tmp,out)
    return dict(url=url,sha256=digest(out),parts=hashes)


def main():
    HERE.mkdir(exist_ok=True,parents=True)
    if shutil.disk_usage(ROOT).free<5e9:
        raise RuntimeError('reserve 5 GB')
    with ThreadPoolExecutor(2) as pool:
        files=dict(zip(['sci','wht'],pool.map(strip,['sci','wht'])))
    url=query(WCS(fits.getheader(HERE/'sci.fits'),naxis=2))
    p=HERE/'ref.tbl'
    if not p.exists():
        tmp=p.with_suffix('.tmp')
        get(url,tmp,100000000)
        if len(Table.read(tmp,format='ascii.ipac'))<30:
            raise ValueError('catalog')
        seal(tmp,p)
    body=b'\n'.join(l for l in p.read_bytes().splitlines() if not l.startswith(b'\\'))
    files['catalog']=dict(url=url,body_sha256=hashlib.sha256(body).hexdigest())
    manifest=RES/'strip089.json'
    if manifest.exists():
        if files!=json.loads(manifest.read_text())['files']:
            raise ValueError('archive changed')
    else:
        save(manifest,dict(tile='089',rows=SPEC['rows'],checked=now(),files=files,step=STEP))


if __name__=='__main__':
    main()
