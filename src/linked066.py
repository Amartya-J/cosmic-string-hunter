"""Search contiguous development windows using a common coordinate frame."""
import json
import sys
import time
import shutil
import numpy as np
import pandas as pd
from scipy.signal import fftconvolve
from astropy.wcs import WCS
from astropy.io import fits
from .base import ROOT,OUT,RES,digest,rng,save
from .crowding066 import load_fit
from .components import detect,pairs,grid,local_psf,tile,fingerprint
from .search import S
from .ingest import robust
from .inject import match
from .replay_components import optimum

PLAN=ROOT/'configs/links066.json'
SPEC=json.loads(PLAN.read_text())
TIMING=RES/'link_timing.json'
FIELDS=RES/'link_fields066.csv'
ROWS=RES/'links066.csv'
REPORT=RES/'links066.json'
WORK=OUT/'links066'
CENTER=np.array([256.,768.])
KEYS=['sum','ends']


def fields(mask):
    out=[]
    for x in range(64,6668-511,544):
        for y in range(64,20448-1535,1568):
            cover=[mask[y+j:y+j+512,x:x+512].mean() for j in (0,512,1024)]
            if min(cover)>=SPEC['min_coverage']:
                out.append(dict(field=len(out),x=x,y=y,fold=(y+768)//4096,
                                lower=cover[0],middle=cover[1],upper=cover[2]))
    return pd.DataFrame(out)


def profile(a,src,normal,off,d,model,noise,kernel,sigma):
    x,y=np.rint(src).astype(int)
    if min(x,511-x,y,1535-y)<46:
        raise ValueError('source outside valid stamp')
    v,u=np.mgrid[-46:47,-46:47].astype(float)
    u+=x-src[0]
    v+=y-src[1]
    side=np.sign(u*normal[0]+v*normal[1]+off)
    u-=side*normal[0]*d/2
    v-=side*normal[1]*d/2
    ang=model.uniform(0,np.pi)
    major=model.uniform(1.6,4.2)
    minor=major*model.uniform(.45,1.)
    r2=((u*np.cos(ang)+v*np.sin(ang))/major)**2+((v*np.cos(ang)-u*np.sin(ang))/minor)**2
    light=np.exp(-r2/2)*SPEC['level']/(2*np.pi*major*minor)
    expected=np.maximum(fftconvolve(light,kernel,mode='same'),0)
    a[y-46:y+47,x-46:x+47]+=noise.poisson(40*expected)*sigma/40


def render(a,models,r,arm,bench=False):
    if arm not in SPEC['arms']:
        raise ValueError(arm)
    if arm=='ORIGINAL':
        return a.astype('f4'),None
    seed=[SPEC['seed'],int(bench),int(r.field)]
    gen=rng(*seed,0)
    b=SPEC['normal_limit_deg']
    angle=np.deg2rad(gen.uniform(-b,b))%np.pi
    n=np.array([np.cos(angle),np.sin(angle)])
    rho=gen.uniform(-SPEC['offset_px'],SPEC['offset_px'])
    split=SPEC['split']/S
    sigma=robust(a[::4,::4])
    out=a.astype(float)
    truth=[]
    reach=256 if arm=='SEAMS' else 544
    endpoints=[]
    for j,v in enumerate([-reach,0,reach]):
        if j==1 and arm=='OUTER_ONLY':
            continue
        model=rng(*seed,1,j)
        off=model.uniform(-.2,.2)*split
        ideal=CENTER+[(rho-n[1]*v)/n[0],v]
        if v:
            endpoints.append((ideal-CENTER)*S)
        phi=angle+np.deg2rad(30 if arm=='ROTATED' and j==2 else 0)
        normal=np.array([np.cos(phi),np.sin(phi)])
        src=ideal+off*normal
        kernel=local_psf(models,src+[r.x,r.y])
        profile(out,src,normal,off,split,model,rng(*seed,2,j),kernel,sigma)
        truth.append(dict(points=np.array([src-normal*split/2,src+normal*split/2]),label=j))
    return out.astype('f4'),dict(theta=np.rad2deg(angle),rho=rho*S,truth=truth,
                                endpoints=np.array(endpoints))


def panel(e):
    return int(np.floor((e['my']/S+768)/512))


def ends(edges,bins):
    """Best minimum weight from outer panels. Separation exceeds the pair radius."""
    side=[panel(e) for e in edges]
    best=None
    result=dict(indices=[],score=0.,theta=0.,rho=0.)
    for ids,lines in bins.items():
        cand=[[],[]]
        for k in ids:
            if side[k] in (0,2) and edges[k]['weight']>0:
                cand[side[k]//2].append(k)
        if not all(cand):
            continue
        def order(k):
            e=edges[k]
            return -e['weight'],e['mx'],e['my'],e['phi'],e['sep']
        keep=[min(group,key=order) for group in cand]
        ab=[edges[k] for k in keep]
        if len({e[tag] for e in ab for tag in ('i','j')})!=4:
            raise ValueError('reused endpoint')
        scores=sorted(e['weight'] for e in ab)
        if best and -scores[0]>best[0]:
            continue
        for h,b in lines:
            a=np.deg2rad(2*h)
            da=sum(abs((e['phi']-a+np.pi/2)%np.pi-np.pi/2) for e in ab)
            dr=sum(abs(e['mx']*np.cos(a)+e['my']*np.sin(a)-.12*b) for e in ab)
            key=(-scores[0],-scores[1],da,dr,h,b)
            if best is None or key<best:
                best=key
                result=dict(indices=keep,score=scores[0],theta=h*2,rho=b*.12)
    return result


def locate(p,edges,ids,truth):
    found={ids[tuple(sorted((edges[k]['i'],edges[k]['j'])))] for k in p['indices']
           if tuple(sorted((edges[k]['i'],edges[k]['j']))) in ids}
    correct={truth['truth'][j]['label'] for j in found}
    angle=np.deg2rad(p['theta'])
    err=abs(truth['endpoints']@np.array([np.cos(angle),np.sin(angle)])-p['rho'])
    delta=abs(p['theta']-truth['theta'])
    return dict(lower_true=0 in correct,upper_true=2 in correct,matches=len(found),
                error=max(err),angle_error=min(delta,180-delta))


def evaluate(data,r,arm,bench=False):
    im,mask,models=data
    sl=np.s_[r.y:r.y+1536,r.x:r.x+512]
    m=mask[sl]
    a,g=render(im[sl],models,r,arm,bench)
    xy=detect(a,m)
    edges=pairs(a,m,xy)
    bins=grid(edges)
    paths={'sum':optimum(edges,bins,False),'ends':ends(edges,bins)}
    row=dict(field=r.field,x=r.x,y=r.y,fold=r.fold,arm=arm,sources=len(xy),pairs=len(edges))
    if g:
        ids,_=match(xy,g)
        row.update(theta=g['theta'],rho=g['rho'],resolved=len(ids))
        if arm=='SEAMS':
            apart=np.vstack([detect(a[j:j+512],m[j:j+512])+[0,j] for j in (0,512,1024)])
            single,_=match(apart,g)
            row.update(seam_joined=len({0,2}&set(ids.values())),seam_clipped=len({0,2}&set(single.values())))
    for name,p in paths.items():
        values=dict(score=p['score'],theta=p['theta'],rho=p['rho'],selected=len(p['indices']))
        if arm in ('ALIGNED','OUTER_ONLY'):
            values.update(locate(p,edges,ids,g))
        row.update({name+'_'+k:v for k,v in values.items()})
    return row


def signature():
    return {**fingerprint(),**{str(p.relative_to(ROOT)):digest(p) for p in [
        PLAN,ROOT/'src/linked066.py',ROOT/'src/crowding066.py',ROOT/'src/replay_components.py',FIELDS]}}


def main(bench):
    im,m,models,_=load_fit()
    data=im,m,models
    f=fields(m)
    if bench:
        f.to_csv(FIELDS,index=False)
        times=[]
        for j,r in enumerate(f.iloc[np.linspace(0,len(f)-1,10,dtype=int)].itertuples()):
            start=time.monotonic()
            evaluate(data,r,SPEC['arms'][1+j%4],True)
            times.append(time.monotonic()-start)
            print(r.field,round(times[-1],3),flush=True)
        projected=len(f)*len(SPEC['arms'])*np.mean(times)
        save(TIMING,dict(inputs=signature(),seconds=times,projected=projected,
                         free_gb=shutil.disk_usage(ROOT).free/1e9))
        print('projected',projected)
        return
    prior=json.loads(TIMING.read_text())
    if (prior['inputs']!=signature() or len(prior['seconds'])!=10
            or prior['projected']>=SPEC['seconds_limit'] or shutil.disk_usage(ROOT).free<2e9
            or FIELDS.read_text()!=f.to_csv(index=False)):
        raise ValueError('benchmark or fields changed')
    WORK.mkdir(exist_ok=True)
    rows=[]
    elapsed=0
    for r in f.itertuples():
        p=WORK/f'{r.field}.json'
        if not p.exists():
            start=time.monotonic()
            records=[evaluate(data,r,arm) for arm in SPEC['arms']]
            save(p,dict(records=records,lock=digest(TIMING),seconds=time.monotonic()-start))
        shard=json.loads(p.read_text())
        if shard['lock']!=digest(TIMING) or [q['arm'] for q in shard['records']]!=SPEC['arms']:
            raise ValueError('checkpoint mismatch')
        rows.extend(shard['records'])
        elapsed+=shard['seconds']
        print(r.field,round(elapsed,2),flush=True)
    pd.DataFrame(rows).to_csv(ROWS,index=False)


if __name__=='__main__':
    main({'benchmark':True,'run':False}[sys.argv[1]])
