"""SIMULATED sources on unmodified ACS subfields, no copied sky noise."""
from scipy.signal import fftconvolve
from .fields import *
from .search import S

def psfs(im):
    t=pd.read_parquet(OUT/'reference.parquet')
    stars=t[(t.mu_class==2)&(t.flags_col==0)&t.mag_auto.between(18.5,22.8)&t.flux_radius.between(1,3.5)]
    kernels=[]
    pos=[]
    for x,y in stars[['x','y']].values:
        u,v=np.mgrid[-7:8,-7:8]
        a=ndi.map_coordinates(windows(im,x,y,10),[u+10+y-round(y),v+10+x-round(x)],order=1)
        k=np.maximum(a-np.median(a),0)
        if not np.isfinite(k).all() or k.sum()<=0:continue
        if np.linalg.norm(np.array(ndi.center_of_mass(k))-7)>.8:continue
        pos.append([x,y])
        kernels.append(k/k.sum())
    if len(kernels)<5:raise ValueError('insufficient PSF stars')
    return cKDTree(pos),np.array(kernels)
def local_psf(models,point):
    tree,k=models
    a=np.median(k[tree.query(point,k=5)[1]],axis=0)
    return a/a.sum()
def inject(im,kernel,random,split,level,mixed=False):
    angle=random.uniform(0,np.pi)
    n=np.array([np.cos(angle),np.sin(angle)])
    tangent=np.array([-n[1],n[0]])
    rho=random.uniform(-25,25)
    center=np.array(im.shape[::-1])/2
    a=im.astype(float).copy()
    # Flux in units of local pixel scatter, 40 simulated quanta per sigma.
    sigma=robust(a[::4,::4])
    truth=[]
    for j,t in enumerate(np.linspace(-168,168,6)+random.uniform(-16,16,6)):
        d=(random.choice(C['splittings']) if mixed else split)/S
        off=(.48 if j==0 else random.uniform(-.28,.28))*d
        src=center+(rho+off)*n+t*tangent
        rad=int(np.ceil(d/2))+32
        x,y=np.round(src).astype(int)
        bottom,top=max(y-rad,0),min(y+rad+1,len(a))
        left,right=max(x-rad,0),min(x+rad+1,a.shape[1])
        v,u=np.mgrid[bottom:top,left:right].astype(float)
        u-=src[0]
        v-=src[1]
        side=np.sign(u*n[0]+v*n[1]+off)
        u-=side*n[0]*d/2
        v-=side*n[1]*d/2
        p=random.uniform(0,np.pi)
        major=random.uniform(1.6,4.2)
        minor=major*random.uniform(.45,1)
        r2=((u*np.cos(p)+v*np.sin(p))/major)**2+((v*np.cos(p)-u*np.sin(p))/minor)**2
        model=np.exp(-r2/2)*level/(2*np.pi*major*minor)
        expected=np.maximum(fftconvolve(model,kernel,mode='same'),0)
        a[bottom:top,left:right]+=random.poisson(expected*40)*sigma/40
        truth.append(dict(points=np.array([src-d*n/2,src+d*n/2]),partial=d/2-abs(off)<2*major,sep=d*S))
    return a.astype('f4'),dict(kind='SIMULATED',theta=np.rad2deg(angle),rho=rho*S,truth=truth,mixed=mixed)
def match(xy,truth):
    tree=cKDTree(xy)
    ids={}
    single=0
    for i,g in enumerate(truth['truth']):
        dist,idx=tree.query(g['points'])
        valid=set(idx[dist<=3])
        if len(valid)==2: ids[tuple(sorted(valid))]=i
        elif len(valid)==1: single+=1
    return ids,single
def assess(rows,paths,xy,truth):
    ids,single=match(xy,truth)
    out=dict(resolved=len(ids),single=single,partial=sum(int(g['partial']) for g in truth['truth']))
    for m,p in paths.items():
        pairs_found={tuple(sorted([rows[k]['i'],rows[k]['j']])) for k in p['indices']}
        da=abs(p['theta']-truth['theta'])
        dr=abs(p['rho']-truth['rho']*(1 if da<90 else -1))
        n=len(pairs_found & ids.keys())
        out['support'+m]=n
        out['hit'+m]=bool(min(da,180-da)<=6 and dr<=.6 and n>=2)
    return out
def scan(a,m):
    xy=detect(a,m)
    rows=pairs(a,m,xy)
    paths=search(rows)
    return xy,rows,paths
def trial(data,where,seed,d=None,level=None,mixed=False,mock=False,detail=False):
    im,mask,models=data
    x,y=where
    a=im[y:y+N,x:x+N].astype('f4')
    m=mask[y:y+N,x:x+N]
    if d is not None:
        a,truth=inject(a,local_psf(models,[x+N/2,y+N/2]),rng(54,seed),d,level,mixed)
    elif mock:
        # Whole-block bootstrap plus small iid detector noise, retain spatial structure.
        a+=rng(74,seed).normal(0,.05*robust(a[::4,::4]),a.shape)
    xy,rows,paths=scan(a,m)
    result=dict(x=int(x),y=int(y),seed=seed,area=float(m.sum()*S*S/3600),sources=len(xy),npairs=len(rows),
                A=paths['A']['score'],B=paths['B']['score'],kind='SIMULATED' if mock or d is not None else 'OBSERVED')
    bins=np.histogram([r['sep'] for r in rows],[.2,.8,1.6,3.2,5])[0]
    result.update({f'bin{i}':int(k) for i,k in enumerate(bins)})
    if d is not None:result.update(assess(rows,paths,xy,truth),split=d,level=level,mixed=mixed)
    if detail:return result,a,m,xy,rows,paths,truth if d is not None else None
    return result
