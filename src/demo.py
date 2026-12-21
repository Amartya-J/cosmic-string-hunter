"""Portable end-to-end toy. No observations or downloads."""
from .gallery import *
from .inject import inject,scan,assess
def main():
    cfg=json.loads((ROOT/'configs/demo.json').read_text())
    out=OUT/'seed-demo'
    out.mkdir(exist_ok=True,parents=True)
    w=WCS(naxis=2)
    w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.crpix=[257,257]
    w.wcs.cdelt=[-S/3600,S/3600]
    w.wcs.crval=[0.,0.]
    y,x=np.mgrid[0:N,0:N]
    a=rng(cfg['seed']).normal(size=(N,N))
    for u,v,r,f in cfg['background']:
        a+=f*np.exp(-((x-u)**2+(y-v)**2)/(2*r*r))
    mask=np.ones_like(a,dtype='uint8')
    mask[:12]=0
    k=np.exp(-((x[:15,:15]-7)**2+(y[:15,:15]-7)**2)/3)
    b,truth=inject(a,k/k.sum(),rng(81,cfg['seed']),cfg['separation'],cfg['level'])
    h=w.to_header()
    h['DATATYPE']='SIMULATED'
    for filename,array in [('field',b),('mask',mask),('control',a)]:
        fits.writeto(out/(filename+'.fits'),array,h,overwrite=True)
    xy,rows,paths=scan(fits.getdata(out/'field.fits'),mask)
    control=scan(a,mask)[2]
    ra,dec=w.all_pix2world(xy[:,0],xy[:,1],0)
    frame=pd.DataFrame(dict(x=xy[:,0],y=xy[:,1],ra=ra,dec=dec,kind='SIMULATED'))
    frame.to_parquet(out/'sources.parquet')
    for row in rows:
        for j,col in enumerate(['i','j'],1):
            i=row[col]
            row.update({f'fits_x{j}':xy[i,0],f'fits_y{j}':xy[i,1],f'ra{j}':ra[i],f'dec{j}':dec[i]})
    pd.DataFrame(rows).assign(kind='SIMULATED').to_parquet(out/'pairs.parquet')
    result=assess(rows,paths,xy,truth)
    d=dict(kind='SIMULATED',x=0,y=0,xy=xy,pairs=rows,paths=paths,control=control,truth=truth,result=result)
    save(out/'field.json',d)
    marks(d,b,'B').save(out/'SIMULATED.png')
    log('SIMULATED',**result)
if __name__=='__main__':main()
