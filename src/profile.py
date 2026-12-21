"""Development microbenchmarks only. The frozen search stays unchanged."""
import time
from collections import defaultdict
from .fields import *
from .search import stamp,support

def faster(rows):
    """Vectorized rho, exact ordered enumeration and conservative score bounds."""
    if not rows:return search([])
    phi,x,y,sep,weight=np.array([[r[k] for k in ['phi','mx','my','sep','weight']] for r in rows]).T
    h=(np.rint(np.rad2deg(phi)/2).astype(int)[:,None]+[0,-1,1,-2,2,-3,3])%90
    a=np.deg2rad(h*2)
    rho=(x[:,None]*np.cos(a)+y[:,None]*np.sin(a))
    bw=(.09+.5*sep)[:,None]
    low=np.ceil((rho-bw)/.12).astype(int)
    high=np.floor((rho+bw)/.12).astype(int)
    votes=defaultdict(list)
    for k,(hs,rs,ls,us) in enumerate(zip(h.tolist(),rho.tolist(),low.tolist(),high.tolist())):
        for hi,r,l,u in zip(hs,rs,ls,us):
            for b in sorted(range(l,u+1),key=lambda v:abs(v*.12-r)):
                votes[hi,b].append(k)
    result=search([])
    weights=weight.tolist()
    for (angle,b),idx in votes.items():
        for m in 'AB':
            upper=len(idx) if m=='A' else sum(weights[k] for k in idx)+1e-10
            if upper<=result[m]['score']:continue
            keep,score=support(rows,idx,m)
            if score>result[m]['score']:
                _,after=support(rows,idx,m,keep[0])
                result[m]=dict(score=score,indices=keep,theta=angle*2,rho=b*.12,drop=score-after,
                    band=max(.09+.5*rows[k]['sep'] for k in keep))
    return result
def timed(f):
    times=[]
    for _ in range(5):
        start=time.perf_counter()
        value=f()
        times.append(time.perf_counter()-start)
    return value,np.median(times)
def main():
    im,mask,fields=load()
    x,y=fields['dev'][0]
    a=im[y:y+N,x:x+N].astype('f4')
    m=mask[y:y+N,x:x+N]
    xy=detect(a,m)
    ij=neighbors(xy*S)[0]
    tree=cKDTree(xy)
    def raw():return sorted((i,j) for i,u in enumerate(xy) for j,v in enumerate(xy) if i<j and .2<=np.linalg.norm(u-v)*S<=5)
    def indexed():return sorted(map(tuple,neighbors(xy*S)[0]))
    def cutouts(cache):
        stored={}
        out=[]
        for i in ij.ravel():
            if not cache or i not in stored:stored[i]=stamp(a,m,xy,i,tree)
            out.append(stored[i])
        return out
    rows=pairs(a,m,xy)
    report={}
    for name,f,g in [('index',raw,indexed),('cutouts',lambda:cutouts(False),lambda:cutouts(True)),('votes',lambda:search(rows),lambda:faster(rows))]:
        original,t=timed(f)
        optimized,u=timed(g)
        if name=='cutouts':
            assert all(np.array_equal(i,j) for left,right in zip(original,optimized) for i,j in zip(left,right))
        else:assert original==optimized
        report[name]=dict(before_ms=t*1e3,after_ms=u*1e3,speedup=t/u)
    save(RES/'profile.json',dict(role='dev',x=x,y=y,n=len(rows),benchmarks=report))
if __name__=='__main__':main()
