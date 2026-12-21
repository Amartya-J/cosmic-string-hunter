"""Publish the full list of close-pair outcomes for independent verification."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .validate_field import V, RES, N, assign, SPEC

def main():
    xy=pd.read_parquet(V/'positions.parquet')
    t=pd.read_parquet(V/'clean.parquet')
    summary=pd.read_csv(RES/'validation_069.csv')
    low, high = SPEC["pair_arcsec"]
    out=[]
    for f in summary[summary.method=='Peaks'].itertuples():
        x,y=f.x,f.y
        good=t[t.x.between(x+12,x+N-13)&t.y.between(y+12,y+N-13)].reset_index(drop=True)
        catalog=good[['x','y']].values
        matches={key:assign(catalog,det[['x','y']].values)
                 for key,det in xy[xy.field==f.field].groupby('method')}
        for i,j in sorted(cKDTree(catalog).query_pairs(high/.03)):
            d=np.linalg.norm(catalog[i]-catalog[j])*.03
            if d<low:continue
            row=dict(field=f.field,tile=SPEC['tile'],sep_arcsec=d)
            for k,u in enumerate([i,j],1):
                for c in ['id','x','y','ra','dec']:row[f'{c}{k}']=good.at[u,c]
            for name in ['Peaks','Photutils','Filtered']:
                mapping=matches.get(name,{})
                row[name]=int(i in mapping)+int(j in mapping)
            out.append(row)
    p=pd.DataFrame(out)
    for method, rows in summary.groupby('method'):
        for n, key in enumerate(('missing', 'one', 'both')):
            if (p[method] == n).sum() != rows[key].sum():
                raise ValueError(f'pair audit disagrees with {method} {key}')
    registration = pd.read_csv(RES/'registration_069.csv')
    outliers = registration.loc[registration.offset >= 1, 'id']
    overlap = p.id1.isin(outliers) | p.id2.isin(outliers)
    p.to_csv(RES/'pairs_069.csv',index=False)
    a,b=p.Peaks==2,p.Filtered==2
    print('both, just Peaks, just filtered, neither',sum(a&b),sum(a&~b),sum(~a&b),sum(~a&~b))
    print('pairs containing registration outliers', int(overlap.sum()))

if __name__=='__main__':main()
