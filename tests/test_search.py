import pytest
from src.search import *
def ideal():
    return [dict(i=i*2,j=2*i+1,phi=0.,sep=.6,mx=0.,my=y,weight=.7) for i,y in enumerate(range(-5,6))]
def test_perpendicular():
    p=search(ideal())
    assert p['A']['score']==11 and p['A']['theta']==0
    assert p['B']['drop']==pytest.approx(.7)
def test_duplicate():
    a=ideal()
    a.extend([a[0]]*100)
    assert search(a)['A']['score']==11
    assert search([])['B']['score']==0
def test_projection():
    assert project(np.array([.0001]),[0],359.9999,0)[0,0]==pytest.approx(-.72)
def test_translation():
    im=np.zeros((90,90))
    im[10:31,10:31]=im[50:71,50:71]=np.exp(-(X**2/5+Y**2/17))
    xy=np.array([[20,20],[60,60]])
    m=np.ones_like(im,dtype='uint8')
    a=pairs(im,m,xy)[0]
    assert a['corr']>.999
    im[50:71,50:71]=im[50:71,50:71].T.copy()
    assert pairs(im,m,xy)[0]['corr']<.9
    assert pairs(im,m,[[1,3],[20,20]])[0]['invalid']
def test_floor():
    a=np.exp(-R2/10)
    m=a>=0
    def score(s):return compare((a,m,s),(a,m,s))
    assert score(1)['unresolved'] and score(1)['weight']<score(.01)['weight']
def test_catalog_recovery_and_removal():
    truth=np.array([[x,y] for y in np.linspace(-5,5,7) for x in (-.4,.4)])
    def scan(xy):
        ij,d,a=neighbors(xy)
        return search([dict(i=i,j=j,sep=r,phi=h,mx=(xy[i,0]+xy[j,0])/2,
               my=(xy[i,1]+xy[j,1])/2,weight=1) for (i,j),r,h in zip(ij,d,a)])['A']
    sky=np.array([[40.,30.],[-20.,15.]])
    hit=scan(np.vstack([sky,truth]))
    assert hit['score']==7 and hit['theta']==0 and hit['rho']==0
    assert scan(sky)['score']==0
def test_dev_provenance():
    from src.fields import RES,OUT,json,WCS,fits,tile
    if not tile.exists() or not (OUT/'observed_pairs.parquet').exists():pytest.skip('needs archive')
    d=json.loads((RES/'dev.json').read_text())
    t=pd.read_parquet(OUT/'observed_pairs.parquet')
    w=WCS(fits.getheader(tile),naxis=2)
    x,y=w.all_world2pix(t.ra1,t.dec1,0)
    assert np.allclose(x,t.x1+d['x']) and np.allclose(y,t.y1+d['y'])
    assert np.allclose(t.mx,((t.x1+t.x2)/2-256)*S,atol=.001)
