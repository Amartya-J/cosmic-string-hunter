"""Audits that work in a clone without any of the survey downloads."""
import json
import numpy as np
import pandas as pd
from src.base import RES,ROOT,digest,rng
from src.regions066 import REPORT,LEDGER,SAMPLE,TIMING,concentration,provenance
from src.photoz066 import MATCH,COUNTS,widths
from src.strip_counts066 import OUTFILE


def read(p):
    return json.loads(p.read_text())


def test_score_concentration():
    edges=[dict(i=2*k,j=2*k+1,weight=w) for k,w in enumerate([.3,.2,.5])]
    chosen=[0,1,2]
    assert concentration(edges,chosen,[1,1,1,2,4,5])==dict(share=.5,warning=True,same=1)
    assert not concentration(edges,chosen,[1,1,2,3,4,4])['warning']
    assert not concentration(edges,chosen,[0]*6)['warning']
    assert concentration(edges,[],[])['share']==0


def test_replay_calls():
    b=read(TIMING)
    r=read(REPORT)
    assert b['inputs']==provenance() and len(b['seconds'])==10
    assert digest(TIMING)==r['timing'] and digest(LEDGER)==r['rows']
    t=pd.read_csv(LEDGER,float_precision='round_trip')
    assert not t.duplicated(['field','arm']).any()
    assert t.share.between(0,1+1e-12).all()
    assert (t.warning==(t.share>=.5)).all()
    for i in range(5):
        base=t[(t.arm=='OBSERVED')&(t.fold!=i)]
        s=t[t.fold==i]
        flags=(1+(base.score.values[:,None]>=s.score.values).sum(0))*20<=len(base)+1
        assert np.array_equal(flags,s.alert)
    old=pd.read_csv(RES/'crowding_calls.csv')
    common=old.merge(t,left_on=['field','condition'],right_on=['field','arm'],validate='1:1')
    assert len(common)==270
    assert (common.similarity_alert==common.alert).all()
    assert (t.counted==(t.alert&~t.hitfull.eq(False))).all()
    assert (t.retained==(t.counted&~t.warning)).all()
    assert (t.span_retained==(t.counted&t.span.ge(1.5))).all()
    for k,v in r['counts'].items():
        s=t[t.arm==k]
        assert len(s)==v['n']
        assert all(s[c].sum()==n for c,n in v.items() if c!='n')


def test_morphology_sample():
    r=read(REPORT)
    assert digest(SAMPLE)==r['sample']
    t=pd.read_csv(SAMPLE)
    selected=t[t.role!='other']
    assert len(t)==r['catalog']['band']
    assert selected.id.is_unique and selected.usable.ge(.98).all()
    assert selected.groupby('match_id').role.nunique().eq(2).all()
    m=selected[selected.role=='merger_vote']
    s=selected[selected.role=='smooth_vote']
    assert (m.odd.ge(.5)&m.merger.ge(.5)&m.responses.ge(10)).all()
    assert (s.smooth.ge(.8)&s.odd.le(.2)&s['first'].ge(20)).all()
    coords=selected[['x','y']].values
    i,j=np.triu_indices(len(coords),1)
    assert (np.max(abs(coords[i]-coords[j]),axis=1)>=512).all()
    assert set(pd.read_csv(LEDGER).id.dropna())==set(selected.id)
    assert selected.groupby('match_id').mu.agg(lambda a:a.max()-a.min()).max()<.217


def test_catalog_geometry():
    t=pd.read_csv(MATCH,float_precision='round_trip')
    r=read(RES/'photoz066.json')
    assert digest(MATCH)==r['sample'] and digest(COUNTS)==r['counts']
    assert t.id.is_unique and len(t)==r['selected']
    assert t.used.sum()==r['used'] and t.isolated.sum()==r['isolated']
    good=t[t.used]
    assert good.classic_id.is_unique and good.separation.le(.30).all() and good.isolated.all()
    assert np.allclose(widths([0,.5,np.nan]),0)
    assert np.allclose(widths(t.classic_lp_zbest),t.lp)
    assert np.allclose(widths(t.classic_ez_z_phot),t.ez)
    assert np.allclose(t.ceiling,.5184)
    assert t[['lp','ez']].ge(0).all().all() and t[['lp','ez']].lt(.5184).all().all()


def test_reconstruct_every_strip():
    t=pd.read_csv(MATCH,float_precision='round_trip')
    s=pd.read_csv(OUTFILE)
    z=pd.read_csv(COUNTS)
    assert read(RES/'strip_counts066.json')['source']==digest(OUTFILE)
    assert len(s)==293*5 and len(z)==293*3
    for j in range(293):
        gen=rng(661301,j)
        ang=gen.uniform(0,np.pi,100)[:,None]
        off=gen.uniform(-.75,.75,100)[:,None]
        a=t[t.field==j]
        x,y=a.u.values,a.v.values
        near=abs(x*np.cos(ang)+y*np.sin(ang)-off)
        along=abs(y*np.cos(ang)-x*np.sin(ang))<=5.04
        for v in [*s[s.field==j].itertuples(),*z[z.field==j].itertuples()]:
            w=a[v.model].values if hasattr(v,'model') else v.width
            n=(along&(near<=w/2)&(w>0)).sum(axis=1)
            assert ((n==0).sum(),(n==1).sum(),(n>=2).sum(),n.max(),n.sum())==(
                v.zero,v.one,v.two_plus,v.maximum,v.total)
            if hasattr(v,'six_plus'):
                assert (n>=6).sum()==v.six_plus


def test_paper_numbers():
    source=(ROOT/'paper/manuscript.tex').read_text()
    for table,key in [(OUTFILE,'width'),(COUNTS,'model')]:
        for _,g in pd.read_csv(table).groupby(key):
            assert f'& {g.zero.sum():,} & {g.one.sum():,} & {g.two_plus.sum():,} & {g.maximum.max()}' in source
    for v in read(RES/'span099.json')['counts'].values():
        assert f"& {v['n']} & {v['before']} & {v['after']}" in source
    r=read(REPORT)['counts']['SHORT']
    assert f"{r['retained']} of {r['counted']}" in source
