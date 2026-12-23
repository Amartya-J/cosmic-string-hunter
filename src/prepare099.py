"""Register and partition tile 099 before opening any scores."""
import hashlib
import json
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from .base import RES,ROOT,OUT,digest,save,rng
from .strip099 import SPEC,HERE
from .ingest import unique,alignment,mask_image

LOCK=RES/'fields099.json'
WORK=OUT/'099'
MASK=WORK/'mask.fits'


def block(x,y):
    return tuple((v-SPEC['start'])//(2*SPEC['step']) for v in (x,y))


def choose(mask):
    blocks={}
    for x in range(SPEC['start'],mask.shape[1]-511,SPEC['step']):
        for y in range(SPEC['start'],mask.shape[0]-511,SPEC['step']):
            if mask[y:y+512,x:x+512].mean()>=SPEC['min_usable']:
                blocks.setdefault(block(x,y),[]).append([x,y])
    gen=rng(SPEC['seed'],99)
    total=sum(map(len,blocks.values()))
    n=min(SPEC['max_injection'],total//3-2)
    groups={'observed':[],'injection':[]}
    for key in gen.permutation(list(blocks)):
        role='injection' if len(groups['injection'])<n else 'observed'
        groups[role].extend(blocks[tuple(key)])
    picks={k:gen.permutation(v)[:n*(1+(k=='observed'))].tolist() for k,v in groups.items()}
    check(picks)
    return picks,dict(windows=total,blocks=len(blocks))


def check(picks):
    if set(picks)!=set(SPEC['roles']):
        raise ValueError('missing partition')
    n=len(picks['injection'])
    if not 30<=n<=SPEC['max_injection'] or len(picks['observed'])!=2*n:
        raise ValueError('count')
    owners={}
    allxy=[]
    for role,coords in picks.items():
        for x,y in coords:
            if any(v not in range(SPEC['start'],lim-511,SPEC['step'])
                   for v,lim in [(x,20480),(y,SPEC['rows'])]):
                raise ValueError('off grid')
            if owners.setdefault(block(x,y),role)!=role:
                raise ValueError('split block')
        allxy.extend(coords)
    if cKDTree(allxy).query_pairs(SPEC['step']-1,p=np.inf):
        raise ValueError('overlap or inadequate gap')


def prepare():
    record=json.loads((RES/'strip099.json').read_text())['files']
    WORK.mkdir(parents=True,exist_ok=True)
    planes={}
    points=np.array(np.meshgrid(np.linspace(0,20479,5),np.linspace(0,SPEC['rows']-1,5))).reshape(2,-1).T
    for k in ['sci','wht']:
        p=HERE/(k+'.fits')
        if digest(p)!=record[k]['sha256']:
            raise ValueError('input drift')
        im,h=fits.getdata(p,header=True,memmap=True)
        if (h['OBJECT']!=f'ACS_I_030MAS_099_{k.upper()}[1/1]' or h['FILTER2']!='F814W'
                or im.shape!=(SPEC['rows'],20480)):
            raise ValueError('wrong image')
        planes[k]=(im,WCS(h,naxis=2))
    im,w=planes['sci']
    weight,v=planes['wht']
    offsets=np.linalg.norm(v.all_world2pix(w.all_pix2world(points,0),0)-points,axis=1)
    if not np.isfinite(offsets).all() or max(offsets)>.01:
        raise ValueError('weight plane misaligned')
    center=w.pixel_to_world(10239.5,10239.5)
    corners=w.pixel_to_world([-.5,20479.5,-.5,20479.5],[-.5,-.5,20479.5,20479.5])
    radius=center.separation(corners).arcsec.max()+5
    gaps={}
    for name,ra,dec in [('066',149.977359924,2.209595771),('069',149.477014168,2.209464852),
                        ('089',150.144156545,2.542931223)]:
        old=SkyCoord(ra,dec,unit='deg',frame=center.frame.name)
        gaps[name]=center.separation(old).arcsec-882
    if radius>441 or min(gaps.values())<=5:
        raise ValueError('overlapping old sky')
    p=HERE/'ref.tbl'
    body=b'\n'.join(l for l in p.read_bytes().splitlines() if not l.startswith(b'\\'))
    if hashlib.sha256(body).hexdigest()!=record['catalog']['body_sha256']:
        raise ValueError('catalog drift')
    ref=Table.read(p,format='ascii.ipac').to_pandas().rename(columns={'flags':'flags_col'})
    ref['id']=ref.index
    ref['x'],ref['y']=w.all_world2pix(ref.ra,ref.dec,0)
    t=unique(ref)
    t=t[t.x.between(20,im.shape[1]-21)&t.y.between(20,im.shape[0]-21)]
    reg=alignment(im,t,WORK)
    records=(WORK/'registration.csv').read_bytes()
    m=mask_image(im,t)
    prior=int(m.sum())
    for i in range(0,len(m),512):
        a=weight[i:i+512]
        m[i:i+512]&=np.isfinite(a)&(a>0)
    sets,eligible=choose(m)
    fits.writeto(MASK,m,w.to_header(),overwrite=True)
    row=dict(tile='099',archive=digest(RES/'strip099.json'),catalog_rows=len(ref),strip_rows=len(t),
             max_weight_displacement_px=max(offsets),weight_rejected=prior-int(m.sum()),
             mask=digest(MASK),registration=reg,cone_gaps_arcsec=gaps,eligible=eligible,sets=sets)
    if LOCK.exists():
        if json.loads(LOCK.read_text())!=json.loads(json.dumps(row,default=lambda a:a.tolist())):
            raise ValueError('changed split')
    else:
        (RES/'registration099.csv').write_bytes(records)
        save(LOCK,row)
    print(eligible,{k:len(v) for k,v in sets.items()},gaps)


if __name__=='__main__':
    prepare()
