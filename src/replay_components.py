"""Independent branch-and-bound replay of development objective maximization.

Uses the frozen detection, grid, edge weights and exact matching oracle.
The bound is independent of traversal. One endpoint cannot be used twice.
"""
from math import nextafter,inf,fsum
import json
import time
import numpy as np
import pandas as pd
from astropy.io import fits
from .components import (RES,OUT,NAMES,SEED,rng,dev_models,tile,detect,pairs,grid,
                         factors,disjoint,local_psf,inject,assess,schedule,BENCH,fingerprint)


def ceiling(table,ids,geometry):
    incident={}
    for k in ids:
        edge=table[k]
        w=1 if geometry else edge['weight']
        for i in (edge['i'],edge['j']):
            if incident.get(i,-1)<w:
                incident[i]=w
    if geometry:
        return len(incident)//2
    return nextafter(fsum(incident.values())/2,inf)


def optimum(table,bins,geometry):
    weights=[p['weight'] for p in table]
    upper=[(len(group) if geometry else fsum(map(weights.__getitem__,group)),group) for group in bins]
    top=0
    tied=[]
    for maximum,ids in sorted(upper,reverse=True):
        if maximum<top or maximum==0:
            break
        if len(ids)>4 and ceiling(table,ids,geometry)<top:
            continue
        keep,score=disjoint(table,ids,'A' if geometry else 'B')
        if not score or score<top:
            continue
        if score>top:
            top=score
            tied=[]
        for h,b in bins[ids]:
            a=np.deg2rad(2*h)
            da=fsum(abs((table[k]['phi']-a+np.pi/2)%np.pi-np.pi/2) for k in keep)
            dr=fsum(abs(table[k]['mx']*np.cos(a)+table[k]['my']*np.sin(a)-b*.12) for k in keep)
            tied.append((da/len(keep),dr/len(keep),h,b,keep))
    _,_,h,b,idx=min(tied,default=(0,0,0,0,()))
    return dict(score=top,indices=list(idx),theta=2*h,rho=b*.12,tied_bins=len(tied))


def replay():
    bench=json.loads(BENCH.read_text())
    if bench['code']!=fingerprint() or len(bench['seconds'])!=10:
        raise ValueError('benchmark mismatch')
    im=fits.getdata(tile,memmap=True)
    m=fits.getdata(OUT/'mask.fits',memmap=True)
    models=dev_models(im)
    fields=json.loads((RES/'splits.json').read_text())['dev'][:90]
    records=[]
    start=time.monotonic()
    for i,((x,y),(d,l)) in enumerate(zip(fields,schedule(90,1),strict=True)):
        a=im[y:y+512,x:x+512]
        mask=m[y:y+512,x:x+512]
        trial,g=inject(a,local_psf(models,[x+256,y+256]),rng(SEED,3,i),d,l)
        for simulated,image in [(True,trial),(False,a)]:
            xy=detect(image,mask)
            edges=pairs(image,mask,xy)
            bins=grid(edges)
            row=dict(field=i,x=x,y=y,split=d,level=l,kind='SIMULATED' if simulated else 'OBSERVED')
            row['sources']=len(xy)
            row['npairs']=len(edges)
            for j,n in enumerate(np.histogram([p['sep'] for p in edges],[.2,.8,1.6,3.2,5])[0]):
                row['bin'+str(j)]=n
            paths={}
            features=[factors(p) for p in edges]
            for name in NAMES:
                table=edges if name in ('geometry','full') else [
                    dict(p,weight=w[name]) for p,w in zip(edges,features)]
                paths[name]=optimum(table,bins,name=='geometry')
            if simulated:
                row.update(assess(edges,paths,xy,g),theta=g['theta'],rho=g['rho'])
            for name,path in paths.items():
                row[name]=path['score']
                for key in ('theta','rho','tied_bins'):
                    row[name+'_'+key]=path[key]
            records.append(row)
        if i%10==0 or i==21:
            print(i,round(time.monotonic()-start,2),flush=True)
    out=OUT/'development_check.csv'
    pd.DataFrame(records).to_csv(out,index=False)
    print('seconds',time.monotonic()-start,flush=True)
    if (RES/'component_fit.csv').exists():
        if out.read_bytes()!=(RES/'component_fit.csv').read_bytes():
            raise ValueError('replay differed')
        print('Byte-identical development replay.')


if __name__=='__main__':
    replay()
