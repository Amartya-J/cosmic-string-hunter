"""Paired, deliberately simplified light profiles for the span stress test."""
import numpy as np
from scipy.signal import fftconvolve
from .base import rng
from .ingest import robust
from .strip099 import SPEC
from .search import S

SEED=SPEC['seed']


def path(a,kernel,i,arm):
    count,span=SPEC['spans'][arm]
    gen=rng(SEED,i,1)
    angle=gen.uniform(0,np.pi)
    n=np.array([np.cos(angle),np.sin(angle)])
    tangent=np.array([-n[1],n[0]])
    rho=gen.uniform(-25,25)
    d=SPEC['split']/S
    result=a.astype(float)
    sigma=robust(a[::4,::4])
    truth=[]
    # Keep both outer sources identical across all four layouts, dropping the middle last.
    for j,pos in enumerate([-0.5,0.5,0][:count]):
        off=gen.uniform(-.20,.20)*d
        src=256+(rho+off)*n+pos*span/S*tangent
        x,y=np.round(src).astype(int)
        stamp=np.s_[y-46:y+47,x-46:x+47]
        v,u=np.mgrid[-46:47,-46:47].astype(float)
        u+=x-src[0]
        v+=y-src[1]
        side=np.sign(n[0]*u+n[1]*v+off)
        u-=side*n[0]*d/2
        v-=side*n[1]*d/2
        p=gen.uniform(0,np.pi)
        major=gen.uniform(1.6,4.2)
        minor=major*gen.uniform(.45,1.)
        r2=((u*np.cos(p)+v*np.sin(p))/major)**2+((v*np.cos(p)-u*np.sin(p))/minor)**2
        model=np.exp(-r2/2)*SPEC['level']/(2*np.pi*major*minor)
        expected=np.maximum(fftconvolve(model,kernel,mode='same'),0)
        # Shared source parameters, independent Poisson draws for each image pixel.
        noise=rng(SEED,i,2,j,list(SPEC['spans']).index(arm))
        result[stamp]+=noise.poisson(40*expected)*sigma/40
        truth.append(dict(points=np.array([src-n*d/2,src+n*d/2]),
                          partial=d/2-abs(off)<2*major,sep=d*S))
    return result.astype('f4'),dict(theta=np.rad2deg(angle),rho=rho*S,truth=truth)


def nuisance(a,i,arm):
    gen=rng(SEED,i,3)
    y,x=np.mgrid[-256:256,-256:256]
    sigma=robust(a[::4,::4])
    if arm=='HALO':
        cx,cy=gen.uniform(-100,100,2)
        radius=gen.uniform(12,48)
        intensity=(20,60,180)[i%3]
        profile=intensity*(1+((x-cx)**2+(y-cy)**2)/radius**2)**-1.8
        return (a+gen.poisson(40*profile)*sigma/40).astype('f4')
    if arm not in ('STRAIGHT','BENT'):
        raise ValueError('unknown nuisance')
    theta=gen.uniform(0,np.pi)
    rho=gen.uniform(-130,130)
    width=gen.uniform(1.3,2.1)
    peak=(6,10,16)[(i//2)%3]
    period=gen.uniform(14,30)
    phase=gen.uniform(0,2*np.pi)
    normal=x*np.cos(theta)+y*np.sin(theta)
    along=y*np.cos(theta)-x*np.sin(theta)
    bend=gen.choice([-1,1])*gen.uniform(15,60) if arm=='BENT' else 0
    factor=1+.45*np.sin(2*np.pi*along/period+phase) if i%2 else 1.
    line=peak*sigma*factor*np.exp(-.5*((normal-rho-bend*(along/256)**2)/width)**2)
    return (a+line).astype('f4')
