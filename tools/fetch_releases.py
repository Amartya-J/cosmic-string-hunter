"""Fetch official source archives without running package build scripts."""
import hashlib,json,subprocess,tarfile,zipfile
from pathlib import Path

target=Path(__file__).resolve().parent/'upstream'
target.mkdir(exist_ok=True)
def fetch(url):
    return subprocess.check_output(['curl','--proto','=https','-fsSL','--max-time','90','--retry','2',url])
def store(name,url,sha):
    path=target/name
    data=path.read_bytes() if path.exists() else fetch(url)
    actual=hashlib.sha256(data).hexdigest()
    if sha and sha!=actual:raise ValueError(f'checksum mismatch {name}')
    if not path.exists():path.write_bytes(data)
    if name.endswith('.gz'):
        with tarfile.open(path) as t:
            assert any(p.endswith('pyproject.toml') for p in t.getnames())
    else:
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None and any(p.endswith('aastex702.cls') for p in z.namelist())
    return dict(name=name,url=url,sha256=actual,bytes=len(data))
if __name__=='__main__':
    lock=target.parent/'upstream.json'
    if lock.exists():
        for item in json.loads(lock.read_text()):
            assert store(item['name'],item['url'],item['sha256'])==item
    else:
        entries=[]
        for package,version in [('sep','1.4.1'),('photutils','3.0.0')]:
            meta=json.loads(fetch(f'https://pypi.org/pypi/{package}/{version}/json'))
            source=next(f for f in meta['urls'] if f['packagetype']=='sdist')
            entries.append(store(source['filename'],source['url'],source['digests']['sha256']))
        entries.append(store('aastex702.zip','https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip',None))
        lock.write_text(json.dumps(entries,indent=2)+'\n')
