"""Development-only offset controls. Translate the full ACS list as a group."""
import json
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from .counterparts import CENTERS,CACHE,MANIFEST,RES,ROOT,load,resolve


def run():
    manifest=json.loads(MANIFEST.read_text())
    ref=pd.read_parquet(ROOT/'data/processed/reference.parquet')
    acs=SkyCoord(ref.ra.values*u.deg,ref.dec.values*u.deg)
    fit=pd.read_csv(RES/'fit_counterparts.csv',dtype={'cosmos2020c':str})
    fit=fit[fit.cone!='outside']
    pos=SkyCoord(fit.ra.values*u.deg,fit.dec.values*u.deg)
    idx,sep,_=pos.match_to_catalog_sky(acs)
    if sep.arcsec.max()>.01 or not np.array_equal(ref.id.values[idx],fit.id.values):
        raise ValueError('reference drift')
    report=[]
    for prefix,center in CENTERS.items():
        cone=prefix.rstrip('_') or 'center'
        c=SkyCoord(center,unit='deg')
        other=load(prefix+'cosmos2020c.tbl',manifest)
        valid=(fit.cone==cone).values
        sample=valid & (pos.separation(c).arcsec<=79)
        use=acs.separation(c).arcsec<102
        sub=acs[use]
        where=np.searchsorted(np.flatnonzero(use),idx[valid])
        tags=resolve(sub,other)[where]
        actual=np.array([isinstance(i,int) for i in tags])
        if not np.array_equal(actual,fit.cosmos2020c[valid].str.isdigit()):
            raise ValueError('association drift')
        dx,dy=pos[valid][actual].spherical_offsets_to(other[tags[actual].astype(int)])
        ex,ny=c.spherical_offsets_to(pos[valid])
        quadrants={}
        flags=Table.read(CACHE/(prefix+'cosmos2020c.tbl'),format='ascii.ipac')['flag_combined']
        ex2,ny2=c.spherical_offsets_to(other)
        environment={}
        for sign_x in [1,-1]:
            for sign_y in [1,-1]:
                keep=((ex.arcsec>=0)==(sign_x==1))&((ny.arcsec>=0)==(sign_y==1))
                label=('N' if sign_y==1 else 'S')+('E' if sign_x==1 else 'W')
                local=((ex2.arcsec>=0)==(sign_x==1))&((ny2.arcsec>=0)==(sign_y==1))
                environment[label]=[int(sum(flags[local]==1)),int(sum(local))]
                quadrants[label]=[int(sum(keep&actual)),int(sum(keep))]
        use_index=where[sample[valid]]
        for angle in range(0,360,30):
            shifted=sub.directional_offset_by(angle*u.deg,10*u.arcsec)
            matched=resolve(shifted,other)[use_index]
            report.append(dict(cone=cone,n=int(sample.sum()),angle=angle,
                shifted_unique=sum(isinstance(i,int) for i in matched),
                original_unique=int(sum(actual[sample[valid]])),
                east_mas=float(np.median(dx.mas)),north_mas=float(np.median(dy.mas)),
                quadrants=quadrants,flag1_total=environment))
    return report


if __name__=='__main__':
    rows=run()
    summary={}
    for key in sorted({r['cone'] for r in rows}):
        g=[r for r in rows if r['cone']==key]
        summary[key]={k:v for k,v in g[0].items() if k not in ('angle','cone','shifted_unique')}
        summary[key]['shifted_unique']=[r['shifted_unique'] for r in g]
    data=dict(shift_arcsec=10,angle_deg=list(range(0,360,30)),footprint_arcsec=79,
              note='Counts and shifts use the inner 79 arcsec. Median COSMOS2020 minus ACS '
                   'offsets and quadrant [unique,total] use the original 89 arcsec sample. '
                   'flag1_total counts flag_combined=1 and total rows across each 90 arcsec cone quadrant. The 12 rotations reuse sky. Do not treat them as independent trials '
                   'or use them to correct the catalog.',cones=summary)
    (RES/'review_offsets.json').write_text(json.dumps(data,indent=2)+'\n')
