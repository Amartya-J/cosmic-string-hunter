from src.profile import *
def test_equivalent():
    for seed in range(12):
        r=rng(300,seed)
        data=[dict(phi=r.uniform(0,np.pi),mx=r.normal(),my=r.normal(),sep=r.uniform(.2,5),weight=r.uniform(),i=i,j=i+1) for i in range(seed*3)]
        assert faster(data)==search(data)
