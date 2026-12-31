"""Blind compact-double search on GalSim COSMOS stamps with untouched controls."""
import json
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .finite_source066 import HALF_LIGHT, RES, ROOT
from .galaxy_light066 import fit_components, model_and_jacobian
from .galsim_transfer import CATALOG, DATA, IMAGES, stamp_grid, verify

PLAN = json.loads((ROOT/'configs/blind_double.json').read_text())
METHODS = ('ordinary', 'projected')


def pair_template(x, y, cx, cy, angle):
    """Unit peak per component. Angle in degrees, coordinates in native pixels."""
    dx,dy=PLAN['separation_px']/2*np.array([np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))])
    width=2*PLAN['sigma_px']**2
    return (np.exp(-((x-cx-dx)**2+(y-cy-dy)**2)/width)
            +np.exp(-((x-cx+dx)**2+(y-cy+dy)**2)/width))


def pose(ident):
    gen=np.random.default_rng([PLAN['seed'],int(ident)])
    angle=gen.uniform(0,180)
    radius=5*np.sqrt(gen.uniform())
    direction=gen.uniform(0,2*np.pi)
    return radius*np.cos(direction),radius*np.sin(direction),angle


def poses():
    return np.array([(u,v,phi) for u in PLAN['grid_xy_px'] for v in PLAN['grid_xy_px']
                     for phi in PLAN['grid_angles_deg']],dtype=float)


def threshold(null_scores):
    scores=np.sort(np.asarray(null_scores,dtype=float))
    if not np.all(np.isfinite(scores)):
        raise ValueError('Undefined calibration score')
    rank=int(np.ceil((1-PLAN['alpha'])*(len(scores)+1)))
    return float(scores[rank-1]) if rank<=len(scores) else np.inf


def build_basis(jac,free):
    cols=jac[:,free]
    norms=np.linalg.norm(cols,axis=0)
    keep=norms>0
    u,s,_=np.linalg.svd(cols[:,keep]/norms[keep],full_matrices=False)
    return u[:,s>1e-6*s[0]]


@dataclass
class SearchFit:
    residual: np.ndarray
    basis: np.ndarray
    x: np.ndarray
    y: np.ndarray
    noise: float

    def scores(self,grid):
        # The compact bank is exactly zero outside this rectangle in binary64.
        bound=np.max(abs(grid[:,:2]))+PLAN['separation_px']/2+40*PLAN['sigma_px']
        keep=(abs(self.x)<=bound)&(abs(self.y)<=bound)
        x,y=self.x[keep],self.y[keep]
        basis=self.basis[keep]
        r=self.residual[keep]
        nuisance=np.einsum('ij,i->j',self.basis,self.residual)
        projected_r=r-np.einsum('ij,j->i',basis,nuisance)
        output={m:[] for m in METHODS}
        for first in range(0,len(grid),25):
            bank=np.column_stack([pair_template(x,y,*p) for p in grid[first:first+25]])
            norm2=np.einsum('ij,ij->j',bank,bank)
            product=np.einsum('ij,ik->jk',basis,bank)
            joint_norm2=norm2-np.sum(product**2,axis=0)
            if np.any(joint_norm2<=1e-12*norm2):
                raise ValueError('Unidentifiable pair template')
            for method,rr,squared in [('ordinary',r,norm2),('projected',projected_r,joint_norm2)]:
                dot=np.einsum('i,ij->j',rr,bank)
                output[method].extend(zip(dot/(self.noise*np.sqrt(squared)),dot/squared))
        return {m:np.array(v) for m,v in output.items()}


def fit_scene(image,x,y,size,noise):
    radius=np.hypot(x,y)
    train=radius<=4*size
    model=fit_components(image,x,y,size,train)
    sky=np.median(image[train&(radius>3*size)])
    peak=max(np.percentile(image[train],99.9)-sky,1e-8)
    lo=np.array([-3,-3,np.log(.35),np.log(.35),-np.inf,np.log(peak)-18])
    hi=np.array([3,3,np.log(3*size),np.log(3*size),np.inf,np.log(peak)+3])
    free=np.r_[np.ones(3,bool),((model.components-lo>1e-4)&(hi-model.components>1e-4)).ravel()]
    params=np.r_[model.sky,model.components.ravel()]
    xf,yf=x[train],y[train]
    predicted,jac=model_and_jacobian(params,xf,yf,size,model.psf_sigma,True)
    return SearchFit(image[train]-predicted,build_basis(jac,free),xf,yf,noise)


def search(image,x,y,size,noise):
    grid=poses()
    stats=fit_scene(image,x,y,size,noise).scores(grid)
    result=[]
    for method,values in stats.items():
        if not np.isfinite(values).all():
            raise ValueError('Nonfinite search')
        k=np.argmax(values[:,0])
        u,v,angle=grid[k]
        result.append(dict(method=method,score=values[k,0],amp=values[k,1],cx=u,cy=v,angle=angle))
    return result


def collect(catalog,images):
    prev=pd.read_csv(RES/'external_inventory.csv').set_index('id')
    inventory=[]
    stamps={}
    for r in catalog:
        ident=int(r['IDENT'])
        row=prev.loc[ident]
        group={'accepted':'calibration','insufficient block coverage':'test'}.get(row.reason)
        info=dict(id=ident,role=group or 'excluded',reason='eligible',cell_x=row.cell_x,cell_y=row.cell_y)
        inventory.append(info)
        if group is None:
            info['reason']=row.reason
            continue
        im,x,y=stamp_grid(images[int(r['GAL_HDU'])])
        size=row.flux_radius/HALF_LIGHT
        radius=np.hypot(x,y)
        noise=np.sqrt(r['NOISE_VARIANCE'])
        if min(-x.min(),x.max(),-y.min(),y.max())<18:
            info['reason']='edge clearance'
        elif (radius<=4*size).sum()<=27 or ((radius>3*size)&(radius<=4*size)).sum()<12:
            info['reason']='training or sky coverage'
        elif not (np.isfinite(im).all() and np.isfinite(noise) and noise>0):
            info['reason']='invalid input'
        else:
            stamps[ident]=(im,x,y,size,noise)
    return pd.DataFrame(inventory),stamps


def scan_group(ids,stamps,strengths):
    rows=[]
    for ident in ids:
        im,x,y,size,noise=stamps[ident]
        for strength in strengths:
            scene=im if strength==0 else im+strength*noise*pair_template(x,y,*pose(ident))
            try:
                records=search(scene,x,y,size,noise)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                records=[dict(method=m,error=str(err)) for m in METHODS]
            rows.extend(dict(id=ident,strength=strength,**r) for r in records)
    return pd.DataFrame(rows)


def assess(rows,cutoffs):
    result=rows.copy()
    result['alert']=[bool(s>max(0,cutoffs[m])) for s,m in zip(result.score,result.method)]
    for idx,r in result[result.strength>0].iterrows():
        u,v,angle=pose(r.id)
        loc=np.hypot(r.cx-u,r.cy-v)
        da=abs((r.angle-angle+90)%180-90)
        result.loc[idx,['midpoint_error','angle_error','localized','recovered']]=[
            loc,da,int(loc<=2 and da<=15),int(r.alert and loc<=2 and da<=15)]
    return result


def run(catalog,images):
    inventory,stamps=collect(catalog,images)
    inventory.to_csv(RES/'blind_inventory.csv',index=False)
    eligible=inventory[inventory.reason=='eligible']
    cal=scan_group(eligible.loc[eligible.role=='calibration','id'],stamps,[0])
    cal.to_csv(RES/'blind_calibration.csv',index=False,float_format='%.12g')
    cutoffs={m:threshold(cal.loc[cal.method==m,'score']) for m in METHODS}
    (RES/'blind_thresholds.json').write_text(json.dumps(cutoffs,indent=2,allow_nan=False)+'\n')
    strengths=PLAN['strength_sky_rms']
    ids=eligible.loc[eligible.role=='test','id']
    scans=scan_group(ids,stamps,[0,*strengths])
    scans.to_csv(RES/'blind_scan.csv',index=False,float_format='%.12g')
    # No truth/pose enters search(). Only after recording each blind maximum is
    # truth used to grade localization or to measure amplitude at the known pose.
    scored=assess(scans,cutoffs)
    scored.to_csv(RES/'blind_outcomes.csv',index=False,float_format='%.12g')
    oracle=[]
    for ident in ids:
        im,x,y,size,noise=stamps[ident]
        truth=np.array([pose(ident)])
        temp=pair_template(x,y,*truth[0])
        base=fit_scene(im,x,y,size,noise).scores(truth)
        for strength in strengths:
            after=fit_scene(im+noise*strength*temp,x,y,size,noise).scores(truth)
            for m in METHODS:
                oracle.append(dict(id=ident,strength=strength,method=m,
                              fraction=(after[m][0,1]-base[m][0,1])/(strength*noise)))
    pd.DataFrame(oracle).to_csv(RES/'blind_oracle.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    from astropy.io import fits
    verify()
    with fits.open(DATA/IMAGES) as hdus:
        run(fits.getdata(DATA/CATALOG),[h.data for h in hdus])
