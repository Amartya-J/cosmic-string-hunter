"""Retrieve the checksum-pinned inverse-variance map for ACS tile 066 only."""
import gzip
import json
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from .base import RAW, RES, digest, seal

RECORD = RES/'weight_archive.json'
META = json.loads(RECORD.read_text())
IMAGE = RAW/'066_wht.fits'
SIZE = META['compressed_bytes']
STEP = 16 * 1024**2


def chunk(lo):
    hi = min(lo+STEP, SIZE)-1
    dest = RAW/f'weight-{lo}.piece'
    if dest.exists() and dest.stat().st_size == hi-lo+1:
        return dest
    tmp, hdr = dest.with_suffix('.tmp'), dest.with_suffix('.hdr')
    subprocess.run(['curl','-fsSL','--max-time','150','--retry','3',
                    '--max-filesize',str(hi-lo+1),'--range',f'{lo}-{hi}',
                    '-D',str(hdr),META['url'],'-o',str(tmp)],check=True)
    if f'bytes {lo}-{hi}/{SIZE}' not in hdr.read_text() or tmp.stat().st_size != hi-lo+1:
        raise IOError('unexpected range')
    tmp.replace(dest)
    hdr.unlink()
    print(hi,flush=True)
    return dest


def verify(path, name):
    if digest(path) != META['sha256'][name]:
        raise IOError(f'weight checksum mismatch for {name}')


def main():
    RAW.mkdir(exist_ok=True,parents=True)
    compressed = IMAGE.with_suffix('.fits.gz')
    if not compressed.exists():
        if shutil.disk_usage(RAW).free < 5e9:
            raise OSError('reserve 5 GB for the weight map')
        with ThreadPoolExecutor(8) as pool:
            pieces = list(pool.map(chunk,range(0,SIZE,STEP)))
        tmp = RAW/'weights.gz.part'
        with tmp.open('wb') as out:
            for p in pieces:
                with p.open('rb') as stream:
                    shutil.copyfileobj(stream,out,1024**2)
        verify(tmp,compressed.name)
        seal(tmp,compressed)
        for p in pieces:
            p.unlink()
    else:
        verify(compressed,compressed.name)
    if not IMAGE.exists():
        tmp = RAW/'weights.fits.part'
        with gzip.open(compressed) as stream, tmp.open('wb') as out:
            while buf := stream.read(1024**2):
                if out.tell()+len(buf)>2e9:
                    raise IOError('unexpected weight map size')
                out.write(buf)
        verify(tmp,IMAGE.name)
        seal(tmp,IMAGE)
    else:
        verify(IMAGE,IMAGE.name)
    print('verified 066 WHT',flush=True)


if __name__ == '__main__':
    main()
