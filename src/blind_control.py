"""Specificity control with the same flux, centroid and covariance as a double."""
import json
import numpy as np
import pandas as pd
from .blind_double import PLAN, RES, collect, pose, search, assess
from .galsim_transfer import CATALOG, DATA, IMAGES, verify


def elongated(x,y,cx,cy,angle):
    a=np.deg2rad(angle)
    u=(x-cx)*np.cos(a)+(y-cy)*np.sin(a)
    v=-(x-cx)*np.sin(a)+(y-cy)*np.cos(a)
    width=PLAN['sigma_px']
    major=np.hypot(width,PLAN['separation_px']/2)
    return (2*width/major)*np.exp(-.5*((u/major)**2+(v/width)**2))


def run(catalog,images):
    inventory,stamps=collect(catalog,images)
    ids=inventory.loc[(inventory.role=='test')&(inventory.reason=='eligible'),'id']
    cutoffs=json.loads((RES/'blind_thresholds.json').read_text())
    rows=[]
    for ident in ids:
        im,x,y,size,noise=stamps[ident]
        control=elongated(x,y,*pose(ident))
        for strength in PLAN['strength_sky_rms']:
            scene=im+noise*strength*control
            for r in search(scene,x,y,size,noise):
                rows.append(dict(id=ident,strength=strength,**r))
    scan=pd.DataFrame(rows)
    scan.to_csv(RES/'blind_elongated_scan.csv',index=False,float_format='%.12g')
    assess(scan,cutoffs).to_csv(RES/'blind_elongated_outcomes.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    from astropy.io import fits
    verify()
    with fits.open(DATA/IMAGES) as hdus:
        run(fits.getdata(DATA/CATALOG),[h.data for h in hdus])
