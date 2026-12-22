import itertools
import numpy as np
from src import search_candidate as new
from src.review_search import collinear


def test_collinear_and_weights():
    for order in itertools.permutations([-3,-1,1,3]):
        assert new.search(collinear(order))['A']['score']==2
    rows=collinear([-3,-1,1,3],{(1,2):1,(0,2):.75,(1,3):.75})
    assert new.search(rows)['B']['score']==1.5


def test_offset_invariance():
    rows=[dict(i=2*i,j=2*i+1,mx=x,my=1.536 if i==0 else 0,
               phi=np.pi/2,sep=3.2,weight=1.) for i,x in enumerate(np.linspace(-5.04,5.04,6))]
    for r in [rows,rows[::-1],rows[3:]+rows[:3]]:
        for p in new.search(r).values():
            assert p['score']==6 and p['theta']==90 and p['rho']==0
            assert p['tied_bins']>1 and 1.56 in p['offsets_at_angle']


def test_mask_invariance():
    xy=np.array([[32.4,32.],[67.4,32.]])
    y,x=np.mgrid[:96,:96]
    image=sum(np.exp(-((x-u)**2+(y-v)**2)/8) for u,v in xy)
    mask=np.ones_like(image,dtype=bool)
    mask[32,38]=False
    scores=[]
    for value in [0.,100.,np.nan]:
        image[32,38]=value
        scores.append(new.pairs(image,mask,xy)[0]['corr'])
    assert min(scores)>.99 and np.ptp(scores)==0


def test_small_graph_oracle():
    gen=np.random.default_rng(302)
    for _ in range(30):
        rows=[dict(i=i,j=j,mx=float(i),my=float(j),phi=0,sep=1,weight=gen.integers(0,9)/8)
              for i,j in itertools.combinations(range(5),2) if gen.random()<.7]
        for method in 'AB':
            chosen,actual=new.disjoint(rows,range(len(rows)),method)
            feasible=[]
            for n in range(3):
                for subset in itertools.combinations(rows,n):
                    if len({p[k] for p in subset for k in ['i','j']})==2*n:
                        feasible.append(sum(1 if method=='A' else p['weight'] for p in subset))
            assert actual==max(feasible)
            assert len({rows[i][k] for i in chosen for k in ['i','j']})==2*len(chosen)
