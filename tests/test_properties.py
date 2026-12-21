from src.inject import *
from src.search import stamp,support,compare
import pytest
@pytest.mark.parametrize('seed',range(5))
def test_crowded(seed):
    random=rng(204,seed)
    rows=[dict(i=i,j=j,weight=random.random()) for i in range(40) for j in range(i+1,40)]
    for method in 'AB':
        keep,_=support(rows,range(len(rows)),method)
        assert len(keep)==20
        assert len({rows[i][k] for i in keep for k in ['i','j']})==40
def test_empty_corrupt_and_boundaries():
    a=np.zeros((128,128))
    mask=np.zeros_like(a,dtype='uint8')
    assert detect(a,mask).shape==(0,2)
    assert scan(a,mask)[2]['A']['score']==0
    assert pairs(a,mask,[[30,20],[70,70]])[0]['invalid']
    mask[:]=1
    a[15:40,15:40]=np.nan
    a[70,70]=np.inf
    assert pairs(a,mask,[[30,20],[70,70]])[0]['invalid']
    for point in [[0,120],[124,40],[87,1],[69,127]]:
        xy=np.array([point])
        with pytest.raises(ValueError):stamp(a,mask,xy,0,cKDTree(xy))
def test_transitive_sky_duplicates():
    t=pd.DataFrame(dict(ra=[0,.00002,.00004,359.99999,1],dec=0.,id=[1,2,3,1,8]))
    assert unique(t).id.tolist()==[1,8]
def test_project_and_tree():
    x=rng(102).uniform(0,24,(80,2))
    ij,d,_=neighbors(x)
    assert set(map(tuple,ij))=={(i,j) for i in range(len(x)) for j in range(i+1,len(x)) if .2<=np.linalg.norm(x[i]-x[j])<=5}
    assert np.allclose(project(np.array([359.99999,.00001]),[.00001,-.00001],0.,0.),[[.036,.036],[-.036,-.036]])
