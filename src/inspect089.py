"""Post hoc control audit for crowding. Only the observed alarm windows are displayed."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image,ImageDraw
from .base import OUT,RES,digest
from .strip089 import HERE
from .transfer089 import CONTROL,INPUTS


def flagged():
    a=pd.read_csv(INPUTS,float_precision='round_trip').query("role=='audit'").copy()
    audit=json.loads(CONTROL.read_text())
    a['pair_rank']=a.npairs.rank(ascending=False,method='min').astype(int)
    for k in ['geometry','full']:
        a[k+'_alarm']=a[k]>audit[k]['strict_cutoff']
    return a[a.geometry_alarm|a.full_alarm].sort_values('pair_rank')


def main():
    image=HERE/'sci.fits'
    if digest(image)!=json.loads((RES/'strip089.json').read_text())['files']['sci']['sha256']:
        raise ValueError('strip mismatch')
    im,h=fits.getdata(image,header=True,memmap=True)
    w=WCS(h,naxis=2)
    t=flagged()
    coords=w.pixel_to_world(t.x.to_numpy()+256,t.y.to_numpy()+256).icrs
    t['ra_icrs_deg'],t['dec_icrs_deg']=coords.ra.deg,coords.dec.deg
    t.to_csv(RES/'alert_windows089.csv',index=False)
    plot=Image.new('RGB',(4*276,((len(t)+3)//4)*298),(255,255,255))
    draw=ImageDraw.Draw(plot)
    for i,r in enumerate(t.itertuples()):
        a=im[r.y:r.y+512,r.x:r.x+512].astype(float)
        z=np.arcsinh((a-np.nanmedian(a))/max(r.pixel_sigma,1e-10))
        z=np.nan_to_num(z,nan=0.)
        stamp=Image.fromarray(np.clip(25+44*z,0,255).astype('uint8'))
        u,v=(i%4)*276,(i//4)*298
        plot.paste(stamp.resize((264,264),Image.Resampling.LANCZOS),(u,v))
        tag=('G' if r.geometry_alarm else '')+('S' if r.full_alarm else '')
        draw.text((u,v+268),f'Window {r.field}    {tag}    {r.npairs:,} pairs',fill=(17,40,60),font_size=14)
    plot.save(OUT/'089/alerts.png')


if __name__=='__main__':
    main()
