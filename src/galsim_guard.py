"""Buffered spatial validation of one and four components with a common optimizer."""
import numpy as np
import pandas as pd
from .finite_source066 import HALF_LIGHT
from .galaxy_light066 import block_view, fit_components, measure
from .galsim_transfer import CATALOG, DATA, IMAGES, RES, stamp_grid, verify


def guard_masks(x,y,size,parity):
    yy,xx=np.indices(x.shape)
    side=(xx//12+yy//12)%2
    radius=np.hypot(x,y)
    interior=(xx%12>=2)&(xx%12<10)&(yy%12>=2)&(yy%12<10)
    train=(side!=parity)&interior&(radius<=4*size)
    view=block_view(radius)
    held=side[::4,::4]==parity
    core=held&(view.max(axis=(1,3))<=2*size)
    ring=held&(view.min(axis=(1,3))>=3*size)&(view.max(axis=(1,3))<=4.5*size)
    return train,core,ring


def run(catalog,images):
    cohort=pd.read_csv(RES/'external_inventory.csv').query("reason=='accepted'").set_index('id')
    records=[]
    for r in catalog:
        ident=int(r['IDENT'])
        if ident not in cohort.index:
            continue
        im,x,y=stamp_grid(images[int(r['GAL_HDU'])])
        size=cohort.loc[ident,'flux_radius']/HALF_LIGHT
        record=dict(id=ident,reason='accepted')
        records.append(record)
        try:
            for count in (1,4):
                squares=[]
                weights=[]
                for k in (0,1):
                    train,core,ring=guard_masks(x,y,size,k)
                    if ring.sum()<12 or not core.any():
                        raise ValueError('insufficient block coverage')
                    model=fit_components(im,x,y,size,train,count=count)
                    metrics=measure(im-model.predict(x,y),core,ring)
                    squares.append(metrics['core_rms']**2)
                    weights.append(core.sum())
                record[f'rms_{count}']=np.sqrt(np.average(squares,weights=weights))
            record['gain_percent']=100*(1-record['rms_4']/record['rms_1'])
        except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:
            record['reason']=str(e)
    return pd.DataFrame(records)


if __name__=='__main__':
    from astropy.io import fits
    verify()
    with fits.open(DATA/IMAGES) as hdus:
        run(fits.getdata(DATA/CATALOG),[h.data for h in hdus]).to_csv(
            RES/'external_guard.csv',index=False,float_format='%.12g')
