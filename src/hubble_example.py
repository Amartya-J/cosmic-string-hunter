"""Recreate the same 066 field with and without the saved injected path."""
import json
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image
from scipy.ndimage import gaussian_filter
from .base import OUT,save
from .crowding066 import tile,load_fit,scene

EXAMPLE=OUT/'how_it_works'


def render(a,med,sig,path):
    scaled=np.arcsinh((a.astype(float)-med)/sig)
    pixels=np.clip(32+46*np.nan_to_num(scaled),0,255).astype('uint8')
    Image.fromarray(pixels).save(path)


def main():
    EXAMPLE.mkdir(exist_ok=True,parents=True)
    data=load_fit()
    t=data[-1].reset_index()
    i=int(t.query("kind=='SIMULATED' and level==300 and split==0.8").field.min())
    raw,obs,*_=scene(data,i,'OBSERVED')
    info,image,xy,edges,paths,g=scene(data,i,'SIMULATED_PATH')
    med=float(np.nanmedian(obs))
    sigma=float(np.nanmedian(abs(obs-med))*1.4826)
    render(obs,med,sigma,EXAMPLE/'before.png')
    render(image,med,sigma,EXAMPLE/'after.png')
    render(image-obs,0.,sigma,EXAMPLE/'only_added.png')
    for name,a in [('sky',obs),('test',image),('signal',image-obs)]:
        sm=gaussian_filter(a.astype(float),1.3)
        render(sm,med if name!='signal' else 0.,sigma*.38,EXAMPLE/(name+'.png'))
    w=WCS(fits.getheader(tile),naxis=2)
    center=w.pixel_to_world(info['x']+256,info['y']+256).icrs
    picked=paths['full']
    selected=[xy[[edges[k]['i'],edges[k]['j']]].tolist() for k in picked['indices']]
    save(EXAMPLE/'example.json',dict(tile='066',field=i,origin=[info['x'],info['y']],
         center_icrs_deg=[center.ra.deg,center.dec.deg],split=info['split'],level=info['level'],
         normal_deg=g['theta'],rho=g['rho'],targets=[z['points'] for z in g['truth']],
         estimated_normal_deg=picked['theta'],estimated_rho=picked['rho'],selected=selected,
         before_sources=raw['sources'],after_sources=info['sources'],valid_pairs=info['npairs'],
         resolved=info['resolved'],support=info['supportfull'],localized=bool(info['hitfull'])))
    print(info)


if __name__=='__main__':
    main()
