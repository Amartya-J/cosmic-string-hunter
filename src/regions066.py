"""Exploratory shared-light diagnostic on 066. Earlier results are immutable."""
import json
import time
import sys
import shutil
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from .base import ROOT,RAW,RES,digest,save,seal,rng
from .archive import get,tile
from .components import local_psf,detect,pairs,grid,assess,inject,SEED
from .crowding066 import load_fit,trail,spread
from .replay_components import optimum
from .span_review import labels,group_ids,recover_bin
from .span_models import path

PLAN=ROOT/'configs/regions066.json'
SPEC=json.loads(PLAN.read_text())
GZH=RAW/'gzh.csv.gz'
TIMING=RES/'region_timing.json'
SAMPLE=RES/'zoo066.csv'
LEDGER=RES/'regions066.csv'
REPORT=RES/'regions066.json'


def provenance():
    files=[PLAN,RES/'crowding_scenes.csv',RES/'crowding_calls.csv',ROOT/'configs/span_stress.json',
           ROOT/'configs/crowding066.json']+[ROOT/'src'/(k+'.py') for k in
           ['regions066','span_models','span_review','crowding066','replay_components']]
    return {str(p.relative_to(ROOT)):digest(p) for p in files}


def targets(mask):
    if not GZH.exists():
        tmp=GZH.with_suffix('.tmp')
        get(SPEC['catalog'],tmp,120000000)
        if digest(tmp)!=SPEC['sha256']:
            raise ValueError('unknown GZH file')
        seal(tmp,GZH)
    if digest(GZH)!=SPEC['sha256']:
        raise ValueError('GZH drift')
    mapping={'t08_odd_feature_total_count':'responses','t06_odd_a01_yes_fraction':'odd',
             't08_odd_feature_a06_merger_fraction':'merger','t01_smooth_or_features_total_count':'first',
             't01_smooth_or_features_a01_smooth_fraction':'smooth','zooniverse_id':'id','GZ_MU_I':'mu'}
    t=pd.read_csv(GZH,usecols=['RA','DEC','imaging',*mapping]).rename(columns=mapping)
    t=t[t.imaging=='COSMOS'].copy()
    t['x'],t['y']=WCS(fits.getheader(tile),naxis=2).all_world2pix(t.RA,t.DEC,0)
    t=t[t.x.between(32,6668)&t.y.between(32,20448)].copy()
    t['x']=t.x.round().astype(int)-256
    t['y']=t.y.round().astype(int)-256
    t['usable']=[mask[y:y+512,x:x+512].mean() if 32<=x<=6668-512 and 32<=y<=20448-512
                 else 0 for x,y in zip(t.x,t.y)]
    t['role']='other'
    good=t.usable.ge(.98)&t.mu.between(0,60)
    mergers=t[good&(t.odd>=.5)&(t.merger>=.5)&(t.responses>=10)]
    smooth=t[good&(t.smooth>=.8)&(t.odd<=.2)&(t['first']>=20)]
    used=[]
    def clear(a):
        return all(max(abs(a.x-b.x),abs(a.y-b.y))>=512 for b in used)
    for a in mergers.sort_values(['merger','id'],ascending=[False,True]).itertuples():
        if clear(a):
            used.append(a)
            t.loc[a.Index,'role']='merger_vote'
    for j,a in enumerate(used.copy()):
        choices=smooth.assign(diff=abs(smooth.mu-a.mu)).sort_values(['diff','id'])
        b=next(v for v in choices.itertuples() if clear(v))
        used.append(b)
        t.loc[b.Index,'role']='smooth_vote'
        t.loc[[a.Index,b.Index],'match_id']=j
    if not used:
        raise ValueError('no eligible matches')
    return t,dict(band=len(t),eligible=int(good.sum()),merger_pool=len(mergers),
                  smooth_pool=len(smooth),matched_sets=len(used)//2)


def concentration(edges,chosen,groups):
    weights={}
    counts={}
    score=sum(edges[k]['weight'] for k in chosen)
    same=0
    for k in chosen:
        edge=edges[k]
        a,b=groups[edge['i']],groups[edge['j']]
        same+=int(a>0 and a==b)
        for key in {a,b}-{0}:
            weights[key]=weights.get(key,0.)+edge['weight']
            counts[key]=counts.get(key,0)+1
    share=max((w for key,w in weights.items() if counts[key]>=2),default=0.)/score if score else 0.
    return dict(share=share,warning=bool(share>=.5),same=same)


def evaluate(a,m,truth=None,previous=None):
    if previous is None:
        xy=detect(a,m)
        edges=pairs(a,m,xy)
        p=optimum(edges,grid(edges),False)
    else:
        xy,edges,chosen=recover_bin(a,m,previous)
        p=dict(indices=chosen,score=previous.full,theta=previous.angle,rho=previous.offset)
    groups=group_ids(labels(a,m),xy)
    keep=p['indices']
    row=dict(score=p['score'],angle=p['theta'],offset=p['rho'],selected=len(keep),
             span=spread(edges,keep,p['theta'],'full'),centroid_peaks=int((np.linalg.norm(xy-256,axis=1)<=50).sum()),
             **concentration(edges,keep,groups))
    if truth is not None:
        row.update(assess(edges,{'full':p},xy,truth))
    return row


def study(bench):
    im,mask,models,t=load_fit()
    d=t.xs('OBSERVED',level=1)
    zoo,stats=targets(mask)
    print(stats,flush=True)
    if bench:
        times=[]
        for i in range(10):
            start=time.monotonic()
            x,y=map(int,d.loc[9*i,['x','y']])
            s=np.s_[y:y+512,x:x+512]
            a,g=path(im[s],local_psf(models,[x+256,y+256]),20000+i,'SHORT')
            evaluate(a,mask[s],g)
            times.append(time.monotonic()-start)
        # Allow a 5x buffer for crowded scenes and trail replays.
        projected=5*np.mean(times)*(360+2*stats['matched_sets'])
        save(TIMING,dict(inputs=provenance(),seconds=times,projected_s=projected,
                         free_gb=shutil.disk_usage(ROOT).free/1e9))
        print(times,projected)
        return
    timing=json.loads(TIMING.read_text())
    if (len(timing['seconds'])!=10 or timing['inputs']!=provenance()
            or timing['projected_s']>=SPEC['timing_limit_s'] or shutil.disk_usage(ROOT).free<2e9):
        raise ValueError('benchmark gate')
    start=time.monotonic()
    old=pd.read_csv(RES/'crowding_scenes.csv',float_precision='round_trip').rename(
        columns=dict(full_theta='angle',full_rho='offset',full_pairs='selected'))
    rows=[]
    for r in old.itertuples():
        s=np.s_[r.y:r.y+512,r.x:r.x+512]
        a,g=im[s],None
        kernel=local_psf(models,[r.x+256,r.y+256])
        if r.condition=='SIMULATED_PATH':
            a,g=inject(a,kernel,rng(SEED,3,r.field),r.split,r.level)
        if r.condition=='SIMULATED_TRAIL':
            a,_=trail(a,r.field,False)
        v=evaluate(a,mask[s],g,r)
        if abs(v['span']-r.full_span)>1.e-10 or (g and v['hitfull']!=r.hitfull):
            raise ValueError('replay mismatch')
        meta=dict(field=r.field,fold=r.fold,x=r.x,y=r.y)
        rows.append(dict(**meta,arm=r.condition,**v))
        if r.condition=='OBSERVED':
            b,g=path(a,kernel,10000+r.field,'SHORT')
            rows.append(dict(**meta,arm='SHORT',**evaluate(b,mask[s],g)))
            if r.field%20==0:
                print(r.field,flush=True)
    for r in zoo[zoo.role!='other'].itertuples():
        s=np.s_[r.y:r.y+512,r.x:r.x+512]
        rows.append(dict(field=int(r.match_id),x=r.x,y=r.y,fold=(r.y+256)//4096,arm=r.role,
                         id=r.id,**evaluate(im[s].astype('f4'),mask[s])))
    o=pd.DataFrame(rows)
    for k in range(5):
        null=o[(o.fold!=k)&(o.arm=='OBSERVED')].score.values
        o.loc[o.fold==k,'cut']=np.sort(null)[-((len(null)+1)//20)]
    o['alert']=o.score>o.cut
    o['counted']=o.alert&~o.hitfull.eq(False)
    o['retained']=o.counted&~o.warning
    o['span_retained']=o.counted&(o.span>=1.5)
    o['multi_peak']=o.centroid_peaks>=2
    counts=o.groupby('arm')[['alert','counted','warning','retained','span_retained','multi_peak']].sum()
    counts['n']=o.groupby('arm').size()
    print(counts.to_string())
    o.to_csv(LEDGER,index=False)
    zoo.to_csv(SAMPLE,index=False)
    save(REPORT,dict(rows=digest(LEDGER),sample=digest(SAMPLE),timing=digest(TIMING),
                     catalog=stats,counts=counts.to_dict('index'),elapsed_s=time.monotonic()-start))


if __name__=='__main__':
    study({'benchmark':True,'run':False}[sys.argv[1]])
