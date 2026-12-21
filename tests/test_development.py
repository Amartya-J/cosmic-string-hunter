import numpy as np
import pandas as pd
import json
from src.development import assign,measure,RES,OUT,N,sources
def test_assignment():
    # The nearest neighbor is shared, but both can be matched.
    assert assign(np.array([[0.,0],[2.,0]]),np.array([[1.,0],[-2.,0]]))=={0:1,1:0}
    assert assign(np.empty((0,2)),np.empty((0,2)))=={}
def test_inputs_and_counts():
    frame=pd.read_csv(RES/'development.csv')
    groups=json.loads((RES/'splits.json').read_text())
    assert set(zip(frame.x,frame.y))==set(map(tuple,groups['dev'][:100]))
    assert frame.groupby('field').method.nunique().eq(3).all()
    assert (frame.both+frame.one+frame.missing==frame.close).all()
    assert (frame.detections-frame.archive_matches==frame.unmatched).all()
    assert (frame.groupby('method').selected.sum()==544).all()
    summary=json.loads((RES/'development.json').read_text())
    for k,t in frame.groupby('method'):
        for col in ['detections','reference','archive_matches','unmatched','matched','both','one','missing']:
            assert t[col].sum()==summary[k][col]
    assert summary['Peaks']['matched']==406 and summary['Photutils']['both']==39
def test_simulated():
    y,x=np.indices((N,N))
    a=np.random.default_rng(12).normal(size=(N,N))
    for i in [101,171]:a+=40*np.exp(-((x-i)**2+(y-170)**2)/10)
    for name in ['Peaks','SEP','Photutils']:
        assert len(sources(a,np.zeros_like(a),name))==0
        xy=sources(a,np.ones_like(a),name)
        assert len(assign(np.array([[101,170],[171,170]]),xy))==2
def test_screening():
    from src.filter_study import choose,brightness
    from src.base import digest,ROOT
    t=pd.read_csv(RES/'filter_study.csv')
    p=json.loads((RES/'filter_lock.json').read_text())
    assert p['code']==digest(ROOT/'src/filter_study.py')
    assert p['cut']==choose(t[t.stage=='fit'])[0]==2
    x=t[t.stage=='check']
    assert len(x)==3*193 and set(x.field)==set(range(100,293))
    assert set(map(tuple,json.loads((RES/'splits.json').read_text())['dev'][100:]))==set(zip(x.x,x.y))
    assert x.groupby('field').size().eq(3).all()
    assert x.groupby('field').close.nunique().eq(1).all()
    a=np.ones((N,N))
    assert brightness(a,a,[[50,50]])[0]==0
    assert brightness(a,np.zeros_like(a),[[50,50]])[0]==-np.inf
def test_source_reconciliation():
    c=pd.read_csv(RES/'filter_study.csv')
    xy=pd.read_parquet(OUT/'filter_sources.parquet')
    for (k,h),z in c[c.stage=='check'].groupby(['method','cut']):
        p=xy[xy.method==k]
        if h:p=p[p.kept]
        assert len(p)==z.detections.sum()
        assert (z.both+z.one+z.missing==z.close).all()
        assert (z.unmatched==z.detections-z.archive_matches).all()
def test_check_pairs():
    from src.development import local
    from scipy.spatial import cKDTree
    xy=pd.read_parquet(OUT/'filter_sources.parquet')
    clean=pd.read_parquet(OUT/'clean.parquet')
    splits=json.loads((RES/'splits.json').read_text())
    hits=[set() for j in range(3)]
    for i,(x,y) in enumerate(splits['dev'][100:],100):
        ref=local(clean,x,y)
        frame=xy[xy.field==i]
        for j,group in enumerate([frame[frame.method=='Peaks'],frame[frame.method=='Photutils'],frame[(frame.method=='Photutils')&frame.kept]]):
            match=assign(ref,group[['fits_x','fits_y']].values-[x,y])
            for a,b in cKDTree(ref).query_pairs(1.6/.03):
                if np.linalg.norm(ref[a]-ref[b])*.03>=.2 and a in match and b in match:
                    hits[j].add((i,a,b))
    assert hits[1]==hits[2] and list(map(len,hits))==[51,76,76]
def test_paired_results():
    from src.paired_dev import analyze
    assert analyze()==json.loads((RES/'paired_dev.json').read_text())
