"""Compile the editable pilot using the supplied official AASTeX release."""
from pathlib import Path
import hashlib,json,shutil,subprocess,zipfile
root=Path(__file__).resolve().parent
tools=root.parent/'tools'
cache=tools/'upstream'
build=root/'build'
build.mkdir(exist_ok=True)
release=next(r for r in json.loads((tools/'upstream.json').read_text()) if r['name']=='aastex702.zip')
archive=cache/release['name']
if hashlib.sha256(archive.read_bytes()).hexdigest()!=release['sha256']:raise ValueError('AASTeX checksum mismatch')
with zipfile.ZipFile(archive) as z:
    for name in ['aastex702.cls','aasjournalv7.1.bst','orcid-ID.png']:
        (build/name).write_bytes(z.read(name))
if (cache/'ulem.sty').exists():
    if hashlib.sha256((cache/'ulem.sty').read_bytes()).hexdigest()!='c97c15736b46cf13071c52070c07aa933fc8253748422d0df56e97286b563685':
        raise ValueError('ulem checksum mismatch')
    shutil.copyfile(cache/'ulem.sty',build/'ulem.sty')
shutil.copyfile(root/'manuscript.tex',build/'manuscript.tex')
shutil.copytree(root/'figures',build/'figures',dirs_exist_ok=True)
for _ in range(2):
    subprocess.run(['pdflatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','manuscript.tex'],cwd=build,check=True)
log=(build/'manuscript.log').read_text(errors='replace')
if 'undefined citations' in log or 'undefined references' in log:raise ValueError('references')
shutil.copyfile(build/'manuscript.pdf',root/'Cosmic_String_Pilot.pdf')
