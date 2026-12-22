"""Frozen 089 calibration, independent controls and conditional path diagnostics."""
import json
import shutil
import sys
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.stats import binomtest
from .components import scan,fingerprint,schedule,SEED,BENCH
from .base import ROOT,RES,OUT,digest,save,rng
from .prepare089 import LOCK,check,MASK
from .strip089 import HERE,SPEC
from .review_wide import dev_models
from .fields import tile
from .ingest import robust
from .inject import inject,local_psf
from .review_statistics import paired
from .grid import agreement,tail

NAMES=SPEC['objectives']
TIMING=RES/'timing089.json'
CONTROL=RES/'alarms089.json'
INPUTS=RES/'control089.csv'
TRIALS=RES/'injections089.csv'


def verify():
    prior=json.loads(BENCH.read_text())
    if prior['code']!=fingerprint() or len(prior['seconds'])!=10:
        raise ValueError('changed scoring code')
    hashes=json.loads((RES/'wide_benchmark.json').read_text())['hashes']
    for p in [tile,OUT/'reference.parquet']:
        if digest(p)!=hashes[str(p.relative_to(ROOT))]:
            raise ValueError('PSF input drift')
    fields=json.loads(LOCK.read_text())
    check(fields['sets'])
    if (fields['archive']!=digest(RES/'strip089.json') or not fields['registration']['pass']
        or fields['mask']!=digest(MASK) or min(fields['cone_gaps_arcsec'].values())<5):
        raise ValueError('image audit mismatch')
    inp=HERE/'sci.fits'
    if digest(inp)!=json.loads((RES/'strip089.json').read_text())['files']['sci']['sha256']:
        raise ValueError('strip mismatch')
    return (fields['sets'],fits.getdata(inp,memmap=True),fits.getdata(MASK,memmap=True),
            dev_models(fits.getdata(tile,memmap=True)))


def provenance():
    files=[LOCK,BENCH,RES/'strip089.json',RES/'wide_benchmark.json']+[
        ROOT/'src'/(f+'.py') for f in ('strip089','prepare089','transfer089','grid','review_statistics')]
    return {**fingerprint(),**{str(p.relative_to(ROOT)):digest(p) for p in files}}


def evaluate(data,role,i):
    fields,im,m,models=data
    key='calibration' if role=='benchmark' else role
    x,y=fields[key][i]
    a=im[y:y+512,x:x+512].astype('f4')
    mask=m[y:y+512,x:x+512]
    if mask.mean()<SPEC['min_usable']:
        raise ValueError('coverage')
    sigma=robust(a[::4,::4])
    info=dict(field=i,x=x,y=y,role=role,kind='SIMULATED',usable=int(mask.sum()),pixel_sigma=sigma)
    g=None
    if role in ('injection','benchmark'):
        bench=role=='benchmark'
        d,l=schedule(len(fields['injection']),41)[i]
        kernel=local_psf(models,[(x+256)%6700,y+256])
        a,g=inject(a,kernel,rng(SEED,42 if bench else 43,i),d,l)
        info.update(split=d,level=l)
    elif role=='calibration':
        a+=rng(SEED,44,i).normal(0,.05*sigma,a.shape)
    elif role=='audit':
        info['kind']='OBSERVED'
    else:
        raise ValueError(role)
    return dict(**info,**scan(a,mask,NAMES,g))


def audit(t):
    m=t[t.role=='calibration'].rename(columns=dict(geometry='A',full='B'))
    v=t[t.role=='audit'].rename(columns=dict(geometry='A',full='B'))
    gate=agreement(v,m)
    results={'agreement':gate,'calibration':len(m),'observed':len(v)}
    calls=[]
    covers=True
    for name,k in zip(NAMES,'AB'):
        scores=m[k].values
        cut=np.sort(scores)[-int(SPEC['target']*(len(m)+1))]
        flags=v[k].values>cut
        if flags.tolist()!=[tail(scores,s)<=SPEC['target'] for s in v[k]]:
            raise ValueError('inconsistent boundary')
        calls.append(flags)
        n=int(flags.sum())
        ci=binomtest(n,len(v)).proportion_ci()
        covers &= bool(ci.low<=SPEC['target']<=ci.high)
        results[name]=dict(strict_cutoff=cut,ties=int(sum(scores==cut)),calibration_above=int(sum(scores>cut)),
                           alarms=n,ci95=list(ci),rate=n/len(v))
    delta=paired(*calls)
    results.update(difference=delta,both_cover_target=covers,
                   equivalent=bool(covers and max(map(abs,delta['ci95']))<SPEC['margin']))
    return results


def run_phase(data,role):
    rows=[]
    dest=OUT/'089'/digest(TIMING)[:16]
    for i in range(len(data[0][role])):
        p=dest/f'{role}-{i}.json'
        if not p.exists():
            save(p,evaluate(data,role,i))
        row=json.loads(p.read_text())
        if row['role']!=role or row['field']!=i or [row['x'],row['y']]!=data[0][role][i]:
            raise ValueError('stale row')
        rows.append(row)
        if i%20==0:
            print(role,i,flush=True)
    return pd.DataFrame(rows)


def recover(data):
    c=pd.read_csv(INPUTS,float_precision='round_trip')
    record=audit(c)
    if json.loads(CONTROL.read_text())!=json.loads(json.dumps(record,default=lambda a:a.tolist())):
        raise ValueError('control audit drift')
    if not record['agreement']['passed']:
        raise ValueError('failed agreement, leave injection fields unopened')
    t=run_phase(data,'injection')
    for name in NAMES:
        t['alarm'+name]=t[name]>record[name]['strict_cutoff']
        t['recover'+name]=t['alarm'+name]&t['hit'+name]
    t.to_csv(TRIALS,index=False)
    print(t.filter(regex='^recover|^hit').sum())


def main(action):
    start=time.monotonic()
    data=verify()
    if action=='benchmark':
        if TIMING.exists():
            raise ValueError('timing already frozen')
        times=[]
        for i in range(10):
            t=time.monotonic()
            evaluate(data,'benchmark',i)
            times.append(time.monotonic()-t)
        estimate=sum(times)*sum(map(len,data[0].values()))/10
        save(TIMING,dict(files=provenance(),seconds=times,projected_s=estimate,
                         free_gb=shutil.disk_usage(ROOT).free/1e9))
        print('projection',estimate,flush=True)
        return
    b=json.loads(TIMING.read_text())
    if (provenance()!=b['files'] or len(b['seconds'])!=10 or b['projected_s']>1500 or
            shutil.disk_usage(ROOT).free<2e9):
        raise ValueError('timing or code mismatch')
    if action=='controls':
        t=pd.concat([run_phase(data,r) for r in ['calibration','audit']],ignore_index=True)
        t.to_csv(INPUTS,index=False)
        record=audit(t)
        save(CONTROL,record)
        print(record)
    elif action=='injections':
        recover(data)
    else:
        raise ValueError(action)
    print(action,'seconds',time.monotonic()-start,flush=True)


if __name__=='__main__':
    main(sys.argv[1])
