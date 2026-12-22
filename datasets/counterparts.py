"""Screen positional counterparts without giving any auxiliary data to the detector."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
import astropy.units as u
from astropy.table import Table
from scipy.spatial import cKDTree
if __package__:
    from .fetch import CENTERS,CACHE,MANIFEST,QUERY,retrieve
else:
    from fetch import CENTERS,CACHE,MANIFEST,QUERY,retrieve

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT/'results'
ACS = 'acs_iphot_sep07'
RADIUS = .5


def resolve(acs, other):
    """A unique association needs exactly one neighbor in both directions."""
    i,j,d,_ = search_around_sky(acs,other,RADIUS*u.arcsec)
    many = (np.bincount(i)[i]>1)|(np.bincount(j)[j]>1)
    tags = np.full(len(acs),'none',dtype=object)
    tags[i[many]] = 'ambiguous'
    tags[i[~many]] = j[~many]
    return tags


def load(key, manifest):
    retrieve(key,True,manifest[key])
    table = Table.read(CACHE/key,format='ascii.ipac')
    return SkyCoord(np.asarray(table['ra'])*u.deg,np.asarray(table['dec'])*u.deg)


def main():
    manifest = json.loads(MANIFEST.read_text())
    clean = pd.read_parquet(ROOT/'data/processed/clean.parquet')
    fields = json.loads((RES/'splits.json').read_text())['dev'][:100]
    pieces = []
    for field,(x,y) in enumerate(fields):
        sel = clean.x.between(x+12,x+499)&clean.y.between(y+12,y+499)
        pieces.append(clean.loc[sel,['id','ra','dec','x','y']].assign(field=field))
    t = pd.concat(pieces,ignore_index=True)
    if len(t)!=544 or not t.id.is_unique or t.x.max()>=6700:
        raise ValueError('fit sample drift')
    pos = SkyCoord(t.ra.values*u.deg,t.dec.values*u.deg)
    t['cone'] = 'outside'
    t[ACS] = -1
    for name in QUERY:
        if name != ACS:
            t[name] = 'outside'
    for prefix,center in CENTERS.items():
        c = SkyCoord(center,unit='deg')
        keep = pos.separation(c).arcsec <= 90-2*RADIUS
        if (t.loc[keep,'cone']!='outside').any():
            raise ValueError('overlapping footprints')
        acs = load(prefix+ACS+'.tbl',manifest)
        idx,sep,_ = pos[keep].match_to_catalog_sky(acs)
        if sep.arcsec.max() > .01 or len(np.unique(idx)) != sum(keep):
            raise ValueError('failed ACS row reconciliation')
        t.loc[keep,'cone'] = prefix.rstrip('_') or 'center'
        t.loc[keep,ACS] = idx
        for name in QUERY:
            if name == ACS:
                continue
            other = load(prefix+name+'.tbl',manifest)
            t.loc[keep,name] = resolve(acs,other)[idx]
    rows = []
    for field,group in t.groupby('field'):
        xy = group[['x','y']].to_numpy()
        for a,b in sorted(cKDTree(xy).query_pairs(1.6/.03)):
            sep = np.linalg.norm(xy[a]-xy[b])*.03
            if sep < .2:
                continue
            p,q = group.iloc[a],group.iloc[b]
            rows.append(dict(field=field,id1=p.id,id2=q.id,arcsec=sep,
                             covered=all(r.cone!='outside' for r in (p,q)),
                             two_unique=all(isinstance(r.cosmos2020c,int) for r in (p,q))))
    pairs = pd.DataFrame(rows)
    t.to_csv(RES/'fit_counterparts.csv',index=False)
    pairs.to_csv(RES/'fit_pair_coverage.csv',index=False)
    print(t.cone.value_counts())
    for k in list(QUERY)[1:]:
        print(k, t[k].map(lambda a:'unique' if isinstance(a,int) else a).value_counts().to_dict())
    print(len(pairs),pairs.covered.sum(),pairs.two_unique.sum())


if __name__=='__main__':
    main()
