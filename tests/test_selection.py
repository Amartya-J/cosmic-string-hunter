import json
import numpy as np
import pandas as pd
import pytest
from astropy.io import fits
from src import selection as sel


def test_photometry():
    a = np.ones((52,52))
    a[26,26] = 5
    loc = np.array([[26,26]])
    w = np.full_like(a,4.)
    mask = np.ones_like(a,bool)
    table = sel.photometry(a,mask,w,loc)
    for radius in sel.RADII:
        flux,sigma = table[radius][0]
        assert flux == 4 and sigma == np.sqrt((sel.D2 <= radius**2).sum()/4)
    for bad in (0,-1,np.inf,np.nan):
        w[26,26] = bad
        assert np.isnan(sel.photometry(a,mask,w,loc)[4]).all()
    with pytest.raises(ValueError,match='crosses'):
        sel.photometry(a,mask,w,np.array([[4,26]]))


def test_relative_noise_veto():
    sample = {4:np.array([[5,1],[5,2],[np.nan,0],[2,.1]])}
    rule = dict(radius=4,flux26=4,fraction=1,noise=1)
    assert sel.selected(sample,rule).tolist() == [True,False,False,False]
    assert sel.selected(sample,rule,False).tolist() == [True,True,False,False]


def test_constraint_and_partition():
    ok = dict(recall=.8,retention=.9,radius=6,fraction_cut=.5,f1=.65)
    bad = [dict(ok,recall=.799,f1=.94),dict(ok,retention=.89,f1=.99)]
    assert sel.choose([ok]+bad) == ok
    with pytest.raises(ValueError):
        sel.choose(bad)
    with pytest.raises(ValueError):
        sel.fit([{'meta':{'field':i}} for i in range(1,101)])


def test_grid_alignment():
    h = fits.Header(dict(NAXIS=2,NAXIS1=20480,NAXIS2=20480,FILTER2='F814W',
                         OBJECT='ACS_I_030MAS_066_SCI[1/1]',CRPIX1=100,CRPIX2=100,
                         CTYPE1='RA---TAN',CTYPE2='DEC--TAN',CDELT1=-1e-5,CDELT2=1e-5))
    weight=h.copy()
    weight['OBJECT']='ACS_I_030MAS_066_WHT[1/1]'
    assert sel.alignment(h,weight)<1.e-4
    weight['CRPIX1']+=.25
    with pytest.raises(ValueError,match='misaligned'):
        sel.alignment(h,weight)


def test_same_pair_retention():
    xy=np.array([[20,20],[32,20],[100,20],[120,20]])
    assert sel.recovered(xy,xy[:2]) == {(0,1)}
    assert not sel.recovered(xy,xy[:2]) & sel.recovered(xy,xy[2:])


def test_unsuccessful_first_grid():
    strict = pd.read_csv(sel.RES/'selection_strict.csv')
    assert len(strict) == 27
    assert strict.matched.max() == 426
    with pytest.raises(ValueError,match='no rule'):
        sel.choose(strict.to_dict('records'))


def test_saved_comparison():
    from src.selection_audit import audit
    rows = pd.read_csv(sel.RES/'selection_check.csv')
    check = json.loads((sel.RES/'selection_summary.json').read_text())
    assert len(rows) == check['fields'] == 193
    assert check['max_wcs_delta_px'] < .01
    assert check['lost_pixels'] == rows.masked.sum()
    assert check['snr_rejected'] == rows.snr_rejected.sum()
    assert check['retained_pairs'] == rows.retained.sum()
    for key,prefix in [('baseline','base_'),('fixed',''),('common','common_')]:
        assert sel.summary(rows,prefix) == check[key]
    assert check['fixed']['selected'] == 1007 and check['fixed']['close'] == 114
    assert audit(rows) == json.loads((sel.RES/'selection_intervals.json').read_text())
    rows.loc[0,'selected'] += 1
    with pytest.raises(ValueError,match='denominator'):
        audit(rows)


def test_lost_pairs():
    pairs = pd.read_csv(sel.RES/'selection_pairs.csv')
    check = pd.read_csv(sel.RES/'selection_check.csv')
    assert pairs.sep_arcsec.between(.2,1.6).all()
    assert len(pairs) == 114 and not pairs.duplicated(['field','id1','id2']).any()
    for row in check.itertuples():
        group = pairs[pairs.field==row.field]
        assert len(group)==row.close
        assert (group.old==2).sum()==row.base_both
        assert (group.new==2).sum()==row.both
        assert ((group.old==2)&(group.new==2)).sum()==row.retained
    lost = pairs[(pairs.old==2)&(pairs.new<2)]
    assert lost.field.value_counts().to_dict()=={136:3,275:1}
    rejected = set()
    for k in (1,2):
        removed = lost[lost[f'baseline_centroid{k}']=='flux']
        rejected.update(removed[f'id{k}'])
    assert len(rejected)==3
