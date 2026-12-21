from pathlib import Path
import json, hashlib, datetime
import yaml
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/'data/raw'
OUT=ROOT/'data/processed'
RES=ROOT/'results'
def config(path=ROOT/'configs/run_config.yaml'):
    c=yaml.safe_load(path.read_text())
    if c['version']!=1 or c['margin_arcsec']<c['range_arcsec'][1] or c['seed']<0:
        raise ValueError('invalid configuration or inadequate margin')
    return c
C=config()
def rng(*keys):
    return np.random.default_rng([C['seed'],*keys])
def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()
def log(event,**kw):
    print(json.dumps(dict(utc=now(),event=event,**kw)),flush=True)
def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def save(path,obj):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False,default=lambda a:a.tolist())+'\n')
    tmp.replace(path)
def seal(tmp,path):
    if path.exists(): raise FileExistsError(path)
    tmp.chmod(0o444)
    tmp.rename(path)
