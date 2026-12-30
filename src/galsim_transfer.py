"""Frozen external transfer test and paired compact-double throughput measurement."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .finite_source066 import HALF_LIGHT, RES, ROOT
from .galaxy_light066 import fit_components, measure, zones
from .subtraction066 import fit_stamp

PLAN = ROOT/'configs/galsim_transfer.json'
DATA = ROOT/'data/raw/galsim_example'
CATALOG = 'real_galaxy_catalog_23.5_example.fits'
SIZES = 'real_galaxy_catalog_23.5_example_fits.fits'
IMAGES = 'real_galaxy_images.fits'


def verify():
    plan = json.loads(PLAN.read_text())
    for folder, hashes in [(DATA,plan['sha256']), (ROOT/'src',plan['source_sha256'])]:
        for name, value in hashes.items():
            if hashlib.sha256((folder/name).read_bytes()).hexdigest() != value:
                raise ValueError(f'Input drift: {name}')


def distance(a, b):
    ra,dec = np.deg2rad(a)
    rb,db = np.deg2rad(b)
    q = np.sin((dec-db)/2)**2 + np.cos(dec)*np.cos(db)*np.sin((ra-rb)/2)**2
    return np.rad2deg(2*np.arcsin(np.sqrt(np.clip(q,0,1))))*3600


def protected_sky():
    used = json.loads((ROOT/'configs/validation_design.json').read_text())['previous']
    reserved = json.loads((RES/'validation_headers.json').read_text())['candidates']
    return list(used.values())+[r['center_icrs_deg'] for r in reserved.values()]


def stamp_grid(image):
    h,w=image.shape
    image=image[:h-h%4,:w-w%4].astype(float)
    y,x=np.indices(image.shape,dtype=float)
    return image,x-(w-1)/2,y-(h-1)/2


def double_templates(x,y,size,source_id,sky_sigma):
    angle = np.random.default_rng(source_id).uniform(0,np.pi)
    u,v = np.cos(angle),np.sin(angle)
    templates = {}
    for name,offset in [('center',0.),('outside',2*size)]:
        pair = np.zeros_like(x)
        for shift in (-5.,5.):
            px,py = shift*u-offset*v, shift*v+offset*u
            if min(px-x.min(),x.max()-px,py-y.min(),y.max()-py)<6:
                return {}
            pair += 5*sky_sigma*np.exp(-((x-px)**2+(y-py)**2)/8)
        templates[name] = pair
    return templates


def score_stamp(image,x,y,size,source_id,noise):
    templates = double_templates(x,y,size,source_id,noise)
    scores = []
    for parity in (0,1):
        train,core,ring = zones(x,y,size,parity)
        yy,xx = np.indices(x.shape)
        held = (xx//4+yy//4)%2 == parity
        for method in ('ellipse','mixture'):
            def residual(scene):
                if method=='ellipse':
                    return fit_stamp(scene,x,y,size,True,held_parity=parity)[1]
                model = fit_components(scene,x,y,size,train)
                return scene-model.predict(x,y)
            original = residual(image)
            metrics = measure(original,core,ring)
            for arm,t in templates.items():
                difference = residual(image+t)-original
                metrics[arm+'_dot'] = np.sum(difference[held]*t[held])
                metrics[arm+'_power'] = np.sum(t[held]**2)
            if not np.isfinite(list(metrics.values())).all():
                raise ValueError('Nonfinite measurement')
            scores.append(dict(id=source_id,fold=parity,method=method,**metrics))
    return scores


def run(catalog, sizes, images):
    if len(catalog)!=100 or len(np.unique(catalog['IDENT']))!=100:
        raise ValueError('Unexpected external catalog')
    radii = dict(zip(sizes['IDENT'],sizes['flux_radius'],strict=True))
    if len(radii)!=len(sizes) or set(radii)!=set(catalog['IDENT']):
        raise ValueError('External catalogs differ')
    previous = protected_sky()
    used, inventory, scores = [],[],[]
    for r in catalog:
        ident = int(r['IDENT'])
        coord = [float(r['RA']),float(r['DEC'])]
        variance = float(r['NOISE_VARIANCE'])
        scale = float(r['PIXEL_SCALE'])
        band = r['BAND']
        if isinstance(band,bytes):
            band=band.decode()
        if band.strip()!='F814W' or not np.isclose(scale,.03):
            raise ValueError('Unexpected image band or scale')
        image = images[int(r['GAL_HDU'])]
        h,w = image.shape
        cell = np.floor(6*(np.array(coord)-[149,1])).astype(int)
        radius = np.hypot(h,w)*scale/2
        record = dict(id=ident,ra=coord[0],dec=coord[1],cell_x=cell[0],cell_y=cell[1],
                      mag=float(r['MAG']),flux_radius=float(radii[ident]),reason='accepted',injection=False)
        inventory.append(record)
        if any(distance(coord,other)<=441+radius for other in previous):
            record['reason']='protected footprint'
            continue
        if any(distance(coord,other)<=radius+other_radius for other,other_radius in used):
            record['reason']='overlapping external stamp'
            continue
        used.append((coord,radius))
        image,x,y=stamp_grid(image)
        size=radii[ident]/HALF_LIGHT
        if not (np.isfinite(image).all() and np.isfinite(size) and size>0 and
                np.isfinite(variance) and variance>0):
            record['reason']='invalid input'
            continue
        folds=[zones(x,y,size,k) for k in (0,1)]
        if any(ring.sum()<12 or not core.any() or train.sum()<=27 or
               not np.any(train & (np.hypot(x,y)>3*size)) for train,core,ring in folds):
            record['reason']='insufficient block coverage'
            continue
        try:
            rows=score_stamp(image,x,y,size,ident,np.sqrt(variance))
        except (ValueError,np.linalg.LinAlgError,FloatingPointError) as e:
            record['reason']='fit failure: '+str(e)
            continue
        record['injection']='center_dot' in rows[0]
        scores.extend(rows)
    return pd.DataFrame(inventory),pd.DataFrame(scores)


def aggregate(inventory,scores):
    records=[]
    for (ident,method),d in scores.groupby(['id','method']):
        if set(d.fold)!={0,1} or len(d)!=2:
            raise ValueError('Incomplete folds')
        record=dict(id=ident,method=method,
                    rms=np.sqrt(np.average(d.core_rms**2,weights=d.core_blocks)),
                    passes=d.peak_mad.max()<=5)
        for name in ('center','outside'):
            if name+'_dot' in d and d[name+'_dot'].notna().all():
                record[name]=d[name+'_dot'].sum()/d[name+'_power'].sum()
        records.append(record)
    wide=pd.DataFrame(records).pivot(index='id',columns='method')
    wide.columns=['_'.join(pair) for pair in wide.columns]
    out=inventory.merge(wide,on='id',validate='one_to_one')
    out['rms_gain_percent']=100*(1-out.rms_mixture/out.rms_ellipse)
    for model in ('mixture','ellipse'):
        out['offset_gain_'+model]=out['outside_'+model]-out['center_'+model]
    return out


def write(inventory,scores):
    inventory.to_csv(RES/'external_inventory.csv',index=False)
    scores.to_csv(RES/'external_subtraction_folds.csv',index=False,float_format='%.12g')
    aggregate(inventory,scores).to_csv(RES/'external_subtraction.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    from astropy.io import fits
    verify()
    with fits.open(DATA/IMAGES) as hdus:
        images=[hdu.data for hdu in hdus]
        write(*run(fits.getdata(DATA/CATALOG),fits.getdata(DATA/SIZES),images))
