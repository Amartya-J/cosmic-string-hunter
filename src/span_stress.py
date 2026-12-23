"""Frozen 066 similarity cutoff and post-search span filter, tested on 099."""
import json
import shutil
import sys
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import ROOT,RES,digest,save
from .prepare099 import SPEC,HERE,WORK,LOCK,check,MASK
from .components import grid,detect,pairs,assess,local_psf,fingerprint
from .crowding066 import spread,load_fit
from .replay_components import optimum
from .span_models import nuisance,path
from .grid import agreement

TIMING=RES/'span_timing.json'
ARMS=['BASE',*SPEC['spans'],*SPEC['artifacts']]
TABLE=RES/'span099.csv'
SUMMARY=RES/'span099.json'


def signature():
    files=[ROOT/'configs/span_stress.json',RES/'component_fit.csv']+[
        ROOT/'src'/(k+'.py') for k in ['strip099','prepare099','crowding066','replay_components',
                                       'span_models','span_stress','grid']]
    return {**fingerprint(),**{str(p.relative_to(ROOT)):digest(p) for p in files}}


def render(data,i,arm):
    im,mask,models,fields=data
    x,y=fields[i]
    sl=np.s_[y:y+512,x:x+512]
    a=im[sl].astype('f4')
    truth=None
    if arm in SPEC['spans']:
        kernel=local_psf(models,[(x+256)%6700,y+256])
        a,truth=path(a,kernel,i,arm)
    elif arm in SPEC['artifacts']:
        a=nuisance(a,i,arm)
    elif arm not in ('OBSERVED','BASE'):
        raise ValueError('unknown arm')
    return a,mask[sl],truth


def evaluate(data,i,arm):
    a,m,g=render(data,i,arm)
    if m.mean()<SPEC['min_usable']:
        raise ValueError('coverage')
    xy=detect(a,m)
    edges=pairs(a,m,xy)
    bins=grid(edges)
    p=optimum(edges,bins,False)
    x,y=data[-1][i]
    row=dict(field=i,x=x,y=y,arm=arm,sources=len(xy),npairs=len(edges),full=p['score'],
             span=spread(edges,p['indices'],p['theta'],'full'),selected=len(p['indices']),
             angle=p['theta'],offset=p['rho'])
    if arm=='OBSERVED':
        row['geometry']=optimum(edges,bins,True)['score']
        counts=np.histogram([r['sep'] for r in edges],[.2,.8,1.6,3.2,5])[0]
        row.update({f'bin{j}':int(b) for j,b in enumerate(counts)})
    if g:
        row.update(assess(edges,{'full':p},xy,g),theta=g['theta'],rho=g['rho'])
    return row


def cutoff(t):
    n=int((len(t)+1)*SPEC['alpha'])
    if len(t)!=90 or n!=4:
        raise ValueError('wrong development calibration')
    return float(np.sort(t.full)[-n])


def benchmark():
    im,mask,models,t=load_fit()
    coords=t.xs('OBSERVED',level=1)[['x','y']].values.tolist()
    data=(im,mask,models,coords)
    times=[]
    arms=[*SPEC['spans'],*SPEC['artifacts'],'STRAIGHT','BENT','LONG']
    for i,arm in enumerate(arms):
        start=time.monotonic()
        evaluate(data,i*9,arm)
        times.append(time.monotonic()-start)
    n=(len(ARMS)+2)*SPEC['max_injection']
    record=dict(inputs=signature(),seconds=times,arms=arms,projected_s=n*np.mean(times),
                images_max=n,free_gb=shutil.disk_usage(ROOT).free/1e9)
    print(times,record['projected_s'],record['free_gb'],flush=True)
    save(TIMING,record)


def fresh(models):
    fields=json.loads(LOCK.read_text())
    check(fields['sets'])
    manifest=RES/'strip099.json'
    sci=HERE/'sci.fits'
    if (not fields['registration']['pass'] or fields['archive']!=digest(manifest)
            or min(fields['cone_gaps_arcsec'].values())<=5 or fields['mask']!=digest(MASK)
            or digest(sci)!=json.loads(manifest.read_text())['files']['sci']['sha256']):
        raise ValueError('input mismatch')
    return (fits.getdata(sci,memmap=True),fits.getdata(MASK,memmap=True),models),fields['sets']


def summarize(t,cut):
    calls={}
    for arm,s in t.groupby('arm',sort=False):
        alarm=s.full>cut
        hit=s.hitfull.eq(True) if arm in SPEC['spans'] else np.ones(len(s),bool)
        flag=alarm&hit
        kept=flag&(s.span>=SPEC['min_span'])
        calls[arm]=dict(n=len(s),alerts=int(alarm.sum()),before=int(flag.sum()),
                        after=int(kept.sum()),lost=int((flag&~kept).sum()))
    return calls


def run():
    prior=json.loads(TIMING.read_text())
    if (prior['inputs']!=signature() or len(prior['seconds'])!=10
            or prior['projected_s']>=SPEC['runtime_limit_s'] or shutil.disk_usage(ROOT).free<2e9):
        raise ValueError('benchmark gate')
    _,_,models,t=load_fit()
    dev=t.xs('OBSERVED',level=1)
    cut=cutoff(dev)
    images,fields=fresh(models)
    key=dict(benchmark=digest(TIMING),partition=digest(LOCK))
    rows=[]
    for role,arms in [('observed',['OBSERVED']),('injection',ARMS)]:
        data=(*images,fields[role])
        for i in range(len(fields[role])):
            f=WORK/f'{role}_{i}.json'
            if not f.exists():
                start=time.monotonic()
                trials=[evaluate(data,i,arm) for arm in arms]
                save(f,dict(key=key,trials=trials,seconds=time.monotonic()-start))
            shard=json.loads(f.read_text())
            if shard['key']!=key or [v['arm'] for v in shard['trials']]!=arms:
                raise ValueError('stale checkpoint')
            rows.extend(shard['trials'])
            if i%10==0:
                print(role,i,flush=True)
        if role=='observed':
            names=dict(geometry='A',full='B')
            gate=agreement(pd.DataFrame(rows).rename(columns=names),dev.rename(columns=names))
            # Both sides are actual sky. Rename the legacy helper's reference label.
            for v in gate['checks'].values():
                v['development']=v.pop('simulated')
            print(gate,flush=True)
            if not gate['passed']:
                save(RES/'span099_stop.json',dict(key=key,agreement=gate))
                raise ValueError('control discrepancy, stop transfer')
    table=pd.DataFrame(rows)
    table.to_csv(TABLE,index=False)
    calls=summarize(table,cut)
    save(SUMMARY,dict(key=key,table=digest(TABLE),cutoff=cut,agreement=gate,counts=calls))
    print(calls)


if __name__=='__main__':
    {'benchmark':benchmark,'run':run}[sys.argv[1]]()
