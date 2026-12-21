"""Checks that do not require a second network request."""
import pytest
from src.fields import *
from src.grid import lock,tail
def test_archive():
    if not tile.exists():pytest.skip('needs tile')
    for p in [tile,cat,RAW/'066.fits.gz']:
        assert p.stat().st_mode&0o222==0
    assert query(WCS(fits.getheader(tile),naxis=2))==C['inputs']['066.tbl']['url']
    assert C['inputs']['066.tbl']['body_sha256']
    assert C['tile']=='066' and C['margin_arcsec']>=5
def test_no_leakage():
    if not (RES/'splits.json').exists():pytest.skip('no split')
    groups={k:np.asarray(v) for k,v in json.loads((RES/'splits.json').read_text()).items()}
    assert len(lock(groups))==12
    for a in groups.values():
        assert len(np.unique(a,axis=0))==len(a)
    assert not cKDTree(np.vstack(list(groups.values()))).query_pairs(N+24,p=np.inf)
def test_null_stats():
    if not (OUT/'mock.parquet').exists() or not (OUT/'untouched.parquet').exists():pytest.skip('no calibration')
    from src.calibration import report
    m=pd.read_parquet(OUT/'mock.parquet')
    r=pd.read_parquet(OUT/'untouched.parquet')
    a=json.loads((RES/'agreement.json').read_text())
    assert set(zip(m.x,m.y)).isdisjoint(set(zip(r.x,r.y)))
    assert a['passed']==all(s['passed'] for s in a['checks'].values())
    v=report(m,r)
    for k in 'AB':
        assert v[k]['alarms']==a[k]['alarms']
        assert 0<=v[k]['mock_exceed']<50
        assert tail(m[k],v[k]['require_strictly_above'])>.05
def test_each_grid_case():
    if not (OUT/'trials.parquet').exists():pytest.skip('requires grid')
    df=pd.read_parquet(OUT/'trials.parquet')
    groups=json.loads((RES/'splits.json').read_text())
    assert df.seed.is_unique
    assert set(zip(df.x,df.y))<=set(map(tuple,groups[df.role.iloc[0]]))
    assert (df.resolved+df.single<=6).all()
    for k in 'AB':
        assert (df['support'+k]<=df.resolved).all()
        assert (df.loc[df['recover'+k],'support'+k]>=2).all()
def test_crowding():
    if not (RES/'crowding.json').exists():pytest.skip('requires calibration')
    a,b=json.loads((RES/'crowding.json').read_text())
    assert a['local_peaks_on_original']>a['archive_objects']>a['clean_objects']
    assert b['local_peaks_on_original']>b['archive_objects']>b['clean_objects']
    assert a['repeat_count']==4 and b['repeat_count']==1
