"""Read-only ACS ingestion. FITS x,y use origin zero throughout."""
import pandas as pd
from scipy.spatial import cKDTree
from scipy import ndimage as ndi
from PIL import Image,ImageDraw
from .archive import tile,cat,Table,WCS,fits,query
from .base import *

def robust(a):
    return float(1.4826*np.nanmedian(abs(a-np.nanmedian(a))))
def windows(im,x,y,r):
    i,j=round(x),round(y)
    if i<r or j<r or i+r>=im.shape[1] or j+r>=im.shape[0]: raise ValueError('clipped')
    return im[j-r:j+r+1,i-r:i+r+1].astype(float)
def overlay(im,points,path,r=24):
    out=Image.new('RGB',(5*150,150*((len(points)+4)//5)),(12,18,31))
    for k,pts in enumerate(points):
        x,y=np.mean(pts,axis=0)
        try: a=windows(im,x,y,r)
        except ValueError: continue
        v=np.arcsinh((a-np.nanmedian(a))/max(robust(a),1e-9))
        img=Image.fromarray(np.clip(36+38*v,0,255).astype('uint8')).convert('RGB').resize((148,148))
        draw=ImageDraw.Draw(img)
        for xx,yy in pts:
            u,v=74+148*(xx-round(x))/(2*r+1),74+148*(yy-round(y))/(2*r+1)
            draw.ellipse((u-9,v-9,u+9,v+9),outline='cyan')
        out.paste(img,(k%5*150,k//5*150))
    out.save(path)
def unique(t):
    # Chord distance avoids RA wrap. Remove all but the first member of a component.
    a,d=np.deg2rad(t[['ra','dec']].values.T)
    xyz=np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
    pairs=cKDTree(xyz).query_pairs(np.deg2rad(.09/3600),output_type='ndarray')
    from scipy.sparse import coo_matrix,csgraph
    m=coo_matrix((np.ones(len(pairs)),pairs.T),shape=(len(t),len(t)))
    labels=csgraph.connected_components(m,directed=False)[1]
    return t.iloc[np.unique(labels,return_index=True)[1]].copy()
def alignment(im,t,out):
    xy=t[['x','y']].values
    sep=cKDTree(xy).query(xy,k=2)[0][:,1]
    ok=t[(sep>36)&(t.flags_col==0)&t.mag_auto.between(18,23.5)&t.flux_radius.between(1,5)].copy()
    ok['cell']=(ok.x*6//im.shape[1])+6*(ok.y*5//im.shape[0])
    ok=ok.sort_values(['flux_radius','mag_auto'])
    ok=pd.concat([ok.drop_duplicates('cell'),ok]).drop_duplicates('id').head(30)
    if len(ok)!=30: raise ValueError('need 30 isolated objects')
    offsets=[]
    for p in ok.itertuples():
        a=windows(im,p.x,p.y,10)
        y,x=np.mgrid[-10:11,-10:11]
        w=np.maximum(a-np.median(a)-2*robust(a),0)*(x*x+y*y<81)
        offsets.append([round(p.x)-p.x+(x*w).sum()/w.sum(),round(p.y)-p.y+(y*w).sum()/w.sum()])
    ok[['dx','dy']]=offsets
    ok['offset']=np.hypot(ok.dx,ok.dy)
    ok.to_csv(out/'registration.csv',index=False)
    overlay(im,[[pt] for pt in ok[['x','y']].values],out/'registration.png',12)
    s=dict(n=len(ok),cells=int(ok.cell.nunique()),median_px=ok.offset.median(),max_px=ok.offset.max(),
           systematic_xy=np.median(offsets,axis=0))
    s['pass']=bool(np.isfinite(offsets).all() and s['median_px']<1 and np.linalg.norm(s['systematic_xy'])<1)
    save(out/'registration.json',s)
    log('registration',**json.loads((out/'registration.json').read_text()))
    if not s['pass']: raise RuntimeError('WCS gate failed. Stop comparisons.')
    return s
def mask_image(im,t):
    h,w=im.shape
    mask=np.ones((h,w),np.uint8)
    for start in range(0,h,512):
        a=im[start:start+512]
        mask[start:start+512]=np.isfinite(a)&(a!=0)&(np.abs(a)<1e6)
    mask[:20]=mask[-20:]=0
    mask[:,:20]=mask[:,-20:]=0
    for p in t[((t.mu_class==2)&(t.mag_auto<23))|((t.flags_col.astype(int)&12)>0)|(t.mag_auto<18)].itertuples():
        x,y=round(p.x),round(p.y)
        r=180 if p.mag_auto<19 else 55
        a,b=max(y-3*r,0),min(y+3*r+1,h)
        c,d=max(x-3*r,0),min(x+3*r+1,w)
        v,u=np.ogrid[a-y:b-y,c-x:d-x]
        mask[a:b,c:d][(u*u+v*v<=r*r)|(abs(u)<10)|(abs(v)<10)|(abs(abs(u)-abs(v))<10)]=0
    return mask
def noise(im,mask,xy):
    tree=cKDTree(xy)
    rows=[]
    for p in xy[::max(1,len(xy)//500)][:500]:
        pts=np.round(p+rng(12,len(rows),int(p[0])).uniform(-120,120,(20,2))).astype(int)
        for x,y in pts[tree.query(pts)[0]>35]:
            if min(x,y)<4 or x+4>=im.shape[1] or y+4>=im.shape[0] or not mask[y-3:y+4,x-3:x+4].all():continue
            a=windows(im,x,y,3)
            rows.append((x,y,a.sum(),robust(a)))
            break
    b=pd.DataFrame(rows,columns=['x','y','sum49','pixel_sigma'])
    if len(b)<30: raise ValueError('insufficient blank apertures')
    return b,dict(n=len(b),pixel_sigma=b.pixel_sigma.median(),sum_sigma=robust(b.sum49),
                  correlation_factor=robust(b.sum49)/(7*b.pixel_sigma.median()))
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    for path in (tile,cat):
        if digest(path)!=C['inputs'][path.name]['sha256']:raise IOError(path)
    im,h=fits.getdata(tile,header=True,memmap=True)
    w=WCS(h,naxis=2)
    if query(w)!=C['inputs'][cat.name]['url']:raise ValueError('wrong footprint')
    t=Table.read(cat,format='ascii.ipac').to_pandas().rename(columns={'flags':'flags_col'})
    t['id']=t.index
    t['x'],t['y']=w.all_world2pix(t.ra,t.dec,0)
    counts={'cone':len(t)}
    t=unique(t)
    counts['unique']=len(t)
    t=t[t.x.between(20,im.shape[1]-21)&t.y.between(20,im.shape[0]-21)]
    counts['inside']=len(t)
    t.to_parquet(OUT/'reference.parquet',index=False)
    reg=alignment(im,t,OUT)
    mask=mask_image(im,t)
    fits.writeto(OUT/'mask.fits',mask,w.to_header(),overwrite=True)
    b,n=noise(im,mask,t[['x','y']].values)
    b.to_parquet(OUT/'noise.parquet',index=False)
    keep=np.ones(len(t),bool)
    for name,sel in [('usable',mask[t.y.round().astype(int),t.x.round().astype(int)]>0),
        ('quality',t.flags_col==0),('galaxies',t.mu_class==1),('mag',t.mag_auto.between(18,26)),
        ('size',t.flux_radius.between(2,25)),('uncertainty',t.magerr_auto.between(0,.2))]:
        keep &= np.asarray(sel)
        counts[name]=int(keep.sum())
    clean=t[keep].copy()
    clean['tile']=C['tile']
    clean.to_parquet(OUT/'clean.parquet',index=False)
    xy=clean[['x','y']].values
    pairs=cKDTree(xy).query_pairs(5/C['scale'],output_type='ndarray')
    dist=np.linalg.norm(xy[pairs[:,0]]-xy[pairs[:,1]],axis=1)
    chosen=pairs[(dist>7)&(dist<130)&(xy[pairs[:,0],0]<6500)&(xy[pairs[:,0],0]>110)&(xy[pairs[:,0],1]>110)&(xy[pairs[:,0],1]<20360)]
    if len(chosen)<30: raise ValueError('need 30 example pairs')
    picked=chosen[rng(7).choice(len(chosen),30,replace=False)]
    overlay(im,xy[picked],OUT/'close.png',85)
    excluded=t[(~keep)&(t.x<6500)&(t.x>40)&t.y.between(40,20440)].sample(15,random_state=C['seed'])
    overlay(im,[[p] for p in excluded[['x','y']].values],OUT/'excluded.png',32)
    save(RES/'ingest.json',dict(tile=C['tile'],counts=counts,area_arcmin2=mask.sum()*C['scale']**2/3600,
        noise=n,registration=reg,examples=clean.id.values[picked],excluded=excluded.id.values))
