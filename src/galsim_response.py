"""Forecast retained matched-template amplitude using only the unaltered fit."""
import numpy as np
import pandas as pd

from .galaxy_light066 import fit_components, model_and_jacobian, zones
from .galsim_transfer import CATALOG, DATA, IMAGES, RES, double_templates, stamp_grid, verify
from .finite_source066 import HALF_LIGHT


def linear_response(training_jac, held_jac, training_signal, held_signal):
    norms=np.linalg.norm(training_jac,axis=0)
    good=norms>0
    design=training_jac[:,good]/norms[good]
    delta=np.linalg.lstsq(design,training_signal,rcond=1e-6)[0]
    removed=np.einsum('ij,jk->ik',held_jac[:,good]/norms[good],delta)
    return held_signal-removed


def forecast(image,x,y,size,templates,parity):
    train,_,_=zones(x,y,size,parity)
    yy,xx=np.indices(image.shape)
    held=(xx//4+yy//4)%2==parity
    model=fit_components(image,x,y,size,train)
    peak=max(np.percentile(image[train],99.9)-np.median(image[train & (np.hypot(x,y)>3*size)]),1e-8)
    lo=np.array([-3.,-3.,np.log(.35),np.log(.35),-np.inf,np.log(peak)-18])
    hi=np.array([3.,3.,np.log(3*size),np.log(3*size),np.inf,np.log(peak)+3])
    free=np.r_[np.ones(3,bool),((model.components-lo>1e-4)&(hi-model.components>1e-4)).ravel()]
    params=np.r_[model.sky,model.components.ravel()]
    _,jt=model_and_jacobian(params,x[train],y[train],size,model.psf_sigma,True)
    _,jh=model_and_jacobian(params,x[held],y[held],size,model.psf_sigma,True)
    features=np.stack([templates['center'],templates['outside']],axis=-1)
    residual=linear_response(jt[:,free],jh[:,free],features[train],features[held])
    return np.sum(residual*features[held],axis=0),np.sum(features[held]**2,axis=0)


def run(catalog,images):
    cohort=pd.read_csv(RES/'external_inventory.csv').query("reason=='accepted' and injection").set_index('id')
    results=[]
    for r in catalog:
        ident=int(r['IDENT'])
        if ident not in cohort.index:
            continue
        im,x,y=stamp_grid(images[int(r['GAL_HDU'])])
        size=cohort.loc[ident,'flux_radius']/HALF_LIGHT
        templates=double_templates(x,y,size,ident,np.sqrt(float(r['NOISE_VARIANCE'])))
        dots,power=np.sum([forecast(im,x,y,size,templates,k) for k in (0,1)],axis=0)
        center,outside=dots/power
        results.append(dict(id=ident,pred_center=center,pred_outside=outside))
    if len(results)!=len(cohort):
        raise ValueError('Forecasts missing')
    return pd.DataFrame(results)


if __name__=='__main__':
    from astropy.io import fits
    verify()
    with fits.open(DATA/IMAGES) as hdus:
        run(fits.getdata(DATA/CATALOG),[h.data for h in hdus]).to_csv(
            RES/'external_response.csv',index=False,float_format='%.12g')
