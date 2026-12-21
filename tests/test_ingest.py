from src.ingest import *
import pytest
def test_neighbors_wrap():
    t=pd.DataFrame(dict(ra=[359.999999,0,1],dec=[0,0,0]))
    assert len(unique(t))==2
def test_mask():
    a=np.ones((600,600))
    a[80,80]=np.nan
    a[90,90]=np.inf
    a[110,110]=0
    m=mask_image(a,pd.DataFrame(dict(mu_class=[2],mag_auto=[21],x=[300],y=[300],flags_col=[0])))
    assert m[100,100] and not any(m[i,i] for i in (0,80,90,110,300,390))
    assert not m[300,405]
    with pytest.raises(ValueError): windows(a,0,5,10)
def test_gate(tmp_path):
    a=np.zeros((500,600))
    p=np.mgrid[45:500:100,45:600:100].reshape(2,-1).T
    t=pd.DataFrame(dict(x=p[:,1],y=p[:,0],id=range(30),flags_col=0,mag_auto=20,flux_radius=2))
    a[p[:,0],p[:,1]]=5
    assert alignment(a,t,tmp_path)['pass']
    with pytest.raises(RuntimeError):alignment(np.roll(a,2,axis=1),t,tmp_path)
def test_real_if_available():
    if not (OUT/"mask.fits").exists():pytest.skip('external tile')
    s=json.loads((RES/'ingest.json').read_text())
    assert len(s['examples'])==30 and s['registration']['pass']
    assert len(pd.read_parquet(OUT/'clean.parquet'))==s['counts']['uncertainty']
    assert fits.getdata(OUT/'mask.fits',memmap=True).shape==(20480,20480)
    assert s['noise']['n']>=30 and 0<s['area_arcmin2']<=104.858
