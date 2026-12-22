"""Descriptive order audit, no threshold selection or scoring on reserved sky."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import ROOT,OUT,RES,digest,rng
from .fields import detect,tile,N
from . import search, search_candidate


def audit():
    if digest(RES/'splits.json')!=json.loads((RES/'lock.json').read_text())['splits']:
        raise ValueError('partition mismatch')
    if not json.loads((RES/'ingest.json').read_text())['registration']['pass']:
        raise ValueError('registration failure')
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    rows=[]
    for i,(x,y) in enumerate(json.loads((RES/'splits.json').read_text())['dev'][:100]):
        if x+N>6700:
            raise ValueError('outside development')
        a=im[y:y+N,x:x+N]
        m=mask[y:y+N,x:x+N]
        xy=detect(a,m)
        for version,method in [('pilot',search),('candidate',search_candidate)]:
            pairs=method.pairs(a,m,xy)
            best=method.search(pairs)
            reverse=method.search(pairs[::-1])
            for key in 'AB':
                p,q=best[key],reverse[key]
                rows.append(dict(field=i,x=x,y=y,version=version,method=key,pairs=len(pairs),
                                 score=p['score'],theta=p['theta'],rho=p['rho'],
                                 reverse_score=q['score'],reverse_theta=q['theta'],reverse_rho=q['rho'],
                                 score_changed=not np.isclose(p['score'],q['score'],atol=1e-12,rtol=0),
                                 line_changed=(p['theta'],p['rho'])!=(q['theta'],q['rho'])))
        if i%10==0:
            print(i,flush=True)
    return pd.DataFrame(rows)


if __name__=='__main__':
    t=audit()
    print(t.groupby(['version','method'])[['score_changed','line_changed']].sum())
    t.to_csv(RES/'review_order.csv',index=False)
