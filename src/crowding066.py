"""Development-only stress test with three disjoint labels for the same underlying sky."""
import json
import sys
import time
import shutil
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import ROOT,OUT,RES,digest,save,rng
from .components import SEED,tile,grid,disjoint,dev_models,inject,local_psf,detect,pairs,assess
from .ingest import robust
from .replay_components import optimum

SPEC=json.loads((ROOT/'configs/crowding066.json').read_text())
BENCH=RES/'crowding_timing.json'
TABLE=RES/'crowding_scenes.csv'
KEYS=['geometry','full']


def load_fit():
    hashes=json.loads((RES/'wide_benchmark.json').read_text())['hashes']
    hashes.update(json.loads((RES/'component_benchmark.json').read_text())['code'])
    hashes['results/component_fit.csv']=json.loads((RES/'component_report.json').read_text())['inputs']['component_fit.csv']
    for p,v in hashes.items():
        if digest(ROOT/p)!=v:
            raise ValueError('input mismatch '+p)
    if not json.loads((RES/'ingest.json').read_text())['registration']['pass']:
        raise ValueError('registration')
    t=pd.read_csv(RES/'component_fit.csv',float_precision='round_trip')
    dev=json.loads((RES/'splits.json').read_text())['dev'][:90]
    for kind in ['OBSERVED','SIMULATED']:
        part=t[t.kind==kind]
        if part[['x','y']].values.tolist()!=dev or part.field.tolist()!=list(range(90)):
            raise ValueError('development windows changed')
    im=fits.getdata(tile,memmap=True)
    return im,fits.getdata(OUT/'mask.fits',memmap=True),dev_models(im),t.set_index(['field','kind'])


def trail(a,i,bench):
    """One artificial linear intensity ridge, not a physical detector simulation."""
    conf=SPEC['trail']
    gen=rng(SPEC['seed'],i,int(bench))
    theta=gen.uniform(0,np.pi)
    rho=gen.uniform(*conf['normal_offset_px'])
    width=gen.uniform(*conf['width_sigma_px'])
    peak=conf['amplitude_pixel_scatter'][(i//2)%3]
    period=gen.uniform(14,30)
    phase=gen.uniform(0,2*np.pi)
    y,x=np.mgrid[-256:256,-256:256]
    normal=x*np.cos(theta)+y*np.sin(theta)
    along=y*np.cos(theta)-x*np.sin(theta)
    factor=1+.45*np.sin(2*np.pi*along/period+phase) if i%2 else 1.
    line=peak*robust(a[::4,::4])*factor*np.exp(-.5*((normal-rho)/width)**2)
    return (a+line).astype('f4'),dict(trail_angle_deg=np.rad2deg(theta),trail_offset_px=rho,
                                    width_px=width,amplitude=peak,modulated=bool(i%2))


def spread(edges,chosen,theta,name):
    """Central weighted range of midpoint projections on the tangent, in arcsec."""
    if len(chosen)<2:
        return 0.
    a=np.deg2rad(theta)
    vals=sorted((-edges[k]['mx']*np.sin(a)+edges[k]['my']*np.cos(a),
                 1. if name=='geometry' else float(edges[k]['weight'])) for k in chosen)
    pos,w=np.asarray(vals).T
    cum=np.cumsum(w)
    lo,hi=np.searchsorted(cum,np.array([.1,.9])*cum[-1])
    return float(pos[hi]-pos[lo])


def scene(data,i,condition,bench=False):
    if not 0<=i<SPEC['fields'] or condition not in SPEC['conditions']:
        raise ValueError('unknown scene')
    im,mask,models,t=data
    base=t.loc[i,'OBSERVED']
    x,y=int(base.x),int(base.y)
    s=np.s_[y:y+512,x:x+512]
    a=im[s]
    m=mask[s]
    truth=None
    meta=dict(field=i,x=x,y=y,condition=condition,fold=(y+256)//4096)
    if condition=='SIMULATED_PATH':
        base=t.loc[i,'SIMULATED']
        a,truth=inject(a,local_psf(models,[x+256,y+256]),rng(SEED,3,i),base.split,base.level)
        meta.update(split=base.split,level=base.level)
    if condition=='SIMULATED_TRAIL':
        a,info=trail(a,i,bench)
        meta.update(info)
    xy=detect(a,m)
    edges=pairs(a,m,xy)
    bins=grid(edges)
    meta.update(sources=len(xy),npairs=len(edges))
    paths={}
    for name in KEYS:
        if condition=='SIMULATED_TRAIL':
            p=optimum(edges,bins,name=='geometry')
        else:
            # These two maxima already exist. Rebuild each winning assignment from pixels.
            if len(edges)!=base.npairs or len(xy)!=base.sources:
                raise ValueError('pair or source count drift')
            theta,rho=base[name+'_theta'],base[name+'_rho']
            key=round(theta/2),round(rho/.12)
            if base[name]==0:
                keep,score=(),0.
            else:
                ids,=[ids for ids,hb in bins.items() if key in hb]
                keep,score=disjoint(edges,ids,'A' if name=='geometry' else 'B')
            if abs(score-base[name])>1e-12:
                raise ValueError('winning bin drift')
            p=dict(score=score,indices=list(keep),theta=theta,rho=rho)
        paths[name]=p
        meta.update({name:p['score'],name+'_span':spread(edges,p['indices'],p['theta'],name),
                     name+'_theta':p['theta'],name+'_rho':p['rho'],name+'_pairs':len(p['indices'])})
    if truth:
        result=assess(edges,paths,xy,truth)
        for name in KEYS:
            if result['hit'+name]!=base['hit'+name]:
                raise ValueError('localization drift')
        meta.update(result)
    return meta,a,xy,edges,paths,truth


def main(bench):
    data=load_fit()
    signed={str(p.relative_to(ROOT)):digest(p) for p in
            [ROOT/'src/crowding066.py',ROOT/'src/replay_components.py',
             ROOT/'configs/crowding066.json',RES/'component_fit.csv']}
    if not bench:
        b=json.loads(BENCH.read_text())
        if (b['files']!=signed or len(b['seconds'])!=10 or
                b['projected_s']>=SPEC['runtime_limit_s'] or shutil.disk_usage(ROOT).free<2e9):
            raise ValueError('timing or input mismatch')
    rows=[]
    times=[]
    for i in ([0,9,18,27,36,45,54,63,72,81] if bench else range(90)):
        start=time.monotonic()
        for cond in SPEC['conditions']:
            rows.append(scene(data,i,cond,bench)[0])
        times.append(time.monotonic()-start)
        if bench or i%10==0:
            print(i,round(sum(times),2),flush=True)
    if bench:
        save(BENCH,dict(files=signed,seconds=times,projected_s=sum(times)*9,
                        free_gb=shutil.disk_usage(ROOT).free/1e9))
    else:
        pd.DataFrame(rows).to_csv(TABLE,index=False)
        print('seconds',sum(times))


if __name__=='__main__':
    main('--benchmark' in sys.argv)
