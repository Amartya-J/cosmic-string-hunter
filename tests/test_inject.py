from src.grid import *
import pytest
def test_inject():
    a=rng(1).normal(size=(N,N))
    k=np.zeros((9,9))
    k[4,4:6]=[.8,.2]
    b,s=inject(a,k,rng(3),1.6,900,True)
    assert s['kind']=='SIMULATED' and len(set(g['sep'] for g in s['truth']))>1
    assert s['truth'][0]['partial'] and np.any(a!=b)
    assert np.array_equal(inject(a,k,rng(3),1.6,900,True)[0],b)
    assert not np.array_equal(inject(a,k.T,rng(3),1.6,900,True)[0],b)
    xy=np.vstack([g['points'] for g in s['truth']])
    assert len(match(xy,s)[0])==6
def test_locks():
    assert tail([1,2,2],2)==.75
    with pytest.raises(ValueError):check(dict(records=[]))
    with pytest.raises(ValueError):validate(dict(dev=np.array([[0,0]]),cal=np.array([[0,0]]),test=np.array([[0,0]])))
    with pytest.raises(ValueError):regions(np.zeros((50,50)))
def test_mismatch():
    a=pd.DataFrame({k:np.arange(10)+1 for k in ['x','y','sources','npairs','bin0','bin1','bin2','bin3','A','B']})
    assert agreement(a,a)['passed']
    assert not agreement(a,a*50)['passed']
def test_replayed_if_present():
    p=OUT/'seed-9'
    if not p.exists():pytest.skip('requires archive replay')
    info=json.loads((p/'field.json').read_text())
    assert info['kind']=='SIMULATED' and info['truth']['mixed']
    assert len(set(r['sep'] for r in info['truth']['truth']))>1
    rows=pd.read_parquet(p/'pairs.parquet')
    w=WCS(fits.getheader(p/'field.fits'))
    assert np.allclose(w.all_world2pix(rows.ra1,rows.dec1,0),[rows.x1,rows.y1])
    for method in 'AB':
        subset=rows[rows['supports_'+method]]
        assert len(set(subset.i)|set(subset.j))==2*len(subset)
def test_noisy_views():
    a=rng(1).normal(size=(N,N))
    k=np.ones((1,1))
    b,t=inject(a,k,rng(503),3.2,900)
    p,q=t['truth'][2]['points']
    assert not np.allclose(windows(b-a,*p,5),windows(b-a,*q,5))
def test_real_catalog_removal():
    from src.catalog import geometry
    if not (RES/'catalog_check.json').exists():pytest.skip('needs development example')
    v=json.loads((RES/'catalog_check.json').read_text())
    p=json.loads((RES/'dev.json').read_text())
    assert v['kind']=='SIMULATED' and v['before']==v['removed']
    rows,a=geometry(np.vstack([p['xy'],v['truth_xy']]))
    assert a==v['injected'] and len(v['correct'])>=6
