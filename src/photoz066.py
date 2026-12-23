"""Illustrative center counts with isolated photometric associations. No pixel search."""
import hashlib
import json
import numpy as np
import pandas as pd
from astropy.table import Table
from astropy.cosmology import FlatLambdaCDM
from scipy.spatial import cKDTree
from .base import RAW,OUT,RES,ROOT,C,digest,save,rng,seal
from .archive import get
from .strip_counts066 import HALF_LENGTH,N

SPEC=json.loads((ROOT/'configs/photoz066.json').read_text())
TABLE=RAW/'cosmos2020c066.tbl'
MATCH=RES/'photoz066.csv'
COUNTS=RES/'photoz_counts066.csv'


def load():
    p=TABLE if TABLE.exists() else TABLE.with_suffix('.part')
    if not p.exists():
        get(SPEC['url'],p,30000000)
    body=b'\n'.join(l for l in p.read_bytes().splitlines() if not l.startswith(b'\\'))
    if hashlib.sha256(body).hexdigest()!=SPEC['body_hash']:
        raise ValueError('catalog changed')
    if p!=TABLE:
        seal(p,TABLE)
    return Table.read(TABLE,format='ascii.ipac').to_pandas()


def unit(t):
    a,b=np.deg2rad(t.ra),np.deg2rad(t.dec)
    return np.column_stack((np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)))


def associations(acs,ref,z):
    v=unit(acs)
    w=unit(z)
    dist,idx=cKDTree(w).query(v,k=2)
    sep=np.rad2deg(2*np.arcsin(dist/2))*3600
    other,back=cKDTree(unit(ref)).query(w[idx[:,0]],k=2)
    second=np.rad2deg(2*np.arcsin(other[:,1]/2))*3600
    ok=(sep[:,0]<=SPEC['match_arcsec'])&(sep[:,1]>SPEC['isolation_arcsec'])
    ok&=(second>SPEC['isolation_arcsec'])&(ref.id.values[back[:,0]]==acs.id.values)
    t=z.iloc[idx[:,0]].reset_index(drop=True)
    good=ok&(t.flag_combined==0)&(t.lp_type==0)&t.lp_zbest.between(0,10)&t.ez_z_phot.between(0,10)
    if t[good].id.duplicated().any():
        raise ValueError('non-unique')
    out=acs[['id','field','u','v']].copy()
    out['separation']=sep[:,0]
    out['isolated']=ok
    out['used']=good
    for name in ['id','lp_zbest','ez_z_phot']:
        out['classic_'+name]=t[name].where(good)
    return out


def widths(z):
    z=np.asarray(z,dtype=float)
    bg=z>SPEC['z_lens']
    model=FlatLambdaCDM(H0=SPEC['H0'],Om0=SPEC['Om0'])
    ratio=np.zeros_like(z)
    ratio[bg]=1-model.comoving_distance(SPEC['z_lens']).value/model.comoving_distance(z[bg]).value
    return ratio*np.rad2deg(8*np.pi*SPEC['tension'])*3600


def main():
    lock=json.loads((RES/'selection_lock.json').read_text())
    if (digest(RES/'splits.json')!=lock['splits'] or any(digest(OUT/p)!=lock['inputs'][p]
            for p in ['clean.parquet','reference.parquet'])):
        raise ValueError('ACS drift')
    dev=json.loads((RES/'splits.json').read_text())['dev']
    catalog=load()
    acs=pd.read_parquet(OUT/'clean.parquet')
    parts=[]
    for i,(x,y) in enumerate(dev):
        u,v=acs.x-x-256,acs.y-y-256
        parts.append(acs.assign(u=u*.03,v=v*.03,field=i)[(abs(u)<256)&(abs(v)<256)])
    selected=pd.concat(parts,ignore_index=True)
    t=associations(selected,pd.read_parquet(OUT/'reference.parquet'),catalog)
    if not t.id.is_unique:
        raise ValueError('overlapping windows')
    t['lp']=widths(t.classic_lp_zbest)
    t['ez']=widths(t.classic_ez_z_phot)
    t['ceiling']=np.rad2deg(8*np.pi*SPEC['tension'])*3600
    t.to_csv(MATCH,index=False)
    records=[]
    for i in range(len(dev)):
        r=t[t.field==i]
        g=rng(661301,i)
        theta=g.uniform(0,np.pi,N)
        offset=g.uniform(-.75,.75,N)
        normal=np.stack([np.cos(theta),np.sin(theta)],axis=1)
        tangent=np.stack([-np.sin(theta),np.cos(theta)],axis=1)
        xy=r[['u','v']].values
        near=abs(normal@xy.T-offset[:,None])
        along=abs(tangent@xy.T)<=HALF_LENGTH
        for name in ['lp','ez','ceiling']:
            w=r[name].values
            n=((near<=w/2)&(w>0)&along).sum(axis=1)
            records.append(dict(field=i,model=name,zero=int((n==0).sum()),one=int((n==1).sum()),
                                two_plus=int((n>=2).sum()),maximum=int(n.max()),total=int(n.sum())))
    tab=pd.DataFrame(records)
    tab.to_csv(COUNTS,index=False)
    agg=tab.groupby('model')[['zero','one','two_plus','total']].sum()
    agg['maximum']=tab.groupby('model').maximum.max()
    result=dict(query_rows=len(catalog),selected=len(t),isolated=int(t.isolated.sum()),used=int(t.used.sum()),
                median_offset=t.loc[t.used,'separation'].median(),lp_background=int(t.lp.gt(0).sum()),
                ez_background=int(t.ez.gt(0).sum()),sample=digest(MATCH),counts=digest(COUNTS),
                scenarios=agg.to_dict('index'))
    save(RES/'photoz066.json',result)
    print(result)


if __name__=='__main__':
    main()
