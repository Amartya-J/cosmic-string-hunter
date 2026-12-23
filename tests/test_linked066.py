"""Offline checks of the geometry, field split, score calls and independent replay."""
import json
from itertools import product
import numpy as np
import pandas as pd
from src.base import RES,digest,rng
from src.linked066 import ends,panel,locate,fields,KEYS,ROWS,FIELDS,REPORT,TIMING,signature
from src.link_report import CALLS,SKY
from src.link_audit import AUDIT
from src.length066 import OUTPUT,COORD,REPORT as LENGTH_REPORT
from src.components import grid


def read(path):
    return json.loads(path.read_text())


def test_weaker_end_by_enumerating_pairs():
    gen=np.random.default_rng(605)
    for _ in range(8):
        e=[dict(i=2*j,j=2*j+1,mx=gen.uniform(-1,1),my=y,phi=gen.uniform(0,.07),
                sep=gen.uniform(.3,1.5),weight=gen.uniform(.05,.95))
           for j,y in enumerate([-16,-15,-14,0,14,15,16])]
        bins=grid(e)
        best=ends(e,bins)
        possible=[min(e[i]['weight'],e[j]['weight']) for group in bins
                  for i,j in product(group,group) if panel(e[i])==0 and panel(e[j])==2]
        assert best['score']==max(possible,default=0)
        if best['indices']:
            assert [panel(e[k]) for k in best['indices']]==[0,2]
        assert ends(e[:4],grid(e[:4]))['score']==0


def test_signed_angle_endpoints():
    p=dict(theta=0,rho=-.24,indices=[0,1])
    g=dict(theta=179.9,endpoints=np.array([[-.24,-16],[-.24,16]]),truth=[dict(label=0),dict(label=2)])
    edges=[dict(i=1,j=0),dict(i=2,j=3)]
    a=locate(p,edges,{(0,1):0,(2,3):1},g)
    assert a['upper_true'] and a['lower_true'] and a['angle_error']<.11 and a['error']==0


def test_locks_and_coverage():
    f=pd.read_csv(FIELDS)
    assert (f[['lower','middle','upper']]>=.98).all().all()
    assert f.x.min()>=32 and (f.x+512).max()<6700 and (f.y+1536).max()<=20448
    i,j=np.triu_indices(len(f),1)
    assert ((abs(f.x.values[i]-f.x.values[j])>=544)|(abs(f.y.values[i]-f.y.values[j])>=1568)).all()
    assert np.array_equal(f.fold,(f.y+768)//4096)
    b=read(TIMING)
    assert len(b['seconds'])==10 and b['inputs']==signature()
    assert np.isclose(np.mean(b['seconds'])*5*len(f),b['projected'])
    assert b['free_gb']>2 and b['projected']<1200
    for name,sha in read(REPORT)['inputs'].items():
        assert digest(RES/name)==sha


def test_all_link_decisions():
    scan=pd.read_csv(ROWS,float_precision='round_trip')
    calls=pd.read_csv(CALLS,float_precision='round_trip')
    assert len(scan)==325 and len(calls)==650
    r=read(REPORT)
    assert not scan.duplicated(['field','arm']).any()
    assert scan.seam_joined.sum()==r['joined'] and scan.seam_clipped.sum()==r['clipped']
    assert scan.seam_joined.dropna().between(0,2).all()
    for k in KEYS:
        v=calls[calls.method==k].reset_index(drop=True)
        assert v[['field','arm','fold']].equals(scan[['field','arm','fold']])
        assert np.array_equal(v.score,scan[k+'_score'])
        for fold,g in v.groupby('fold'):
            null=v[(v.fold!=fold)&(v.arm=='ORIGINAL')]
            assert not set(null.field)&set(g.field)
            flags=(1+(null.score.values[:,None]>=g.score.values).sum(0))*20<=1+len(null)
            assert np.array_equal(flags,g.alert)
        for arm,g in v.groupby('arm'):
            values=r['counts'][k][arm]
            assert values['alerts']==g.alert.sum()
            if arm not in ['ALIGNED','OUTER_ONLY']:
                assert not g.recovered.any()
                continue
            s=scan.loc[g.index]
            a,b=np.deg2rad(s.theta),np.deg2rad(s[k+'_theta'])
            errs=[abs((s.rho-np.sin(a)*y)*np.cos(b)/np.cos(a)+np.sin(b)*y-s[k+'_rho'])
                  for y in [-16.32,16.32]]
            err=np.maximum(*errs)
            assert np.allclose(err,s[k+'_error'])
            ok=(s[k+'_lower_true'].eq(True)&s[k+'_upper_true'].eq(True)&(err<=.6)
                &(abs(np.cos(a-b))>=np.cos(np.deg2rad(6))))
            assert np.array_equal(ok,g.localized)
            assert np.array_equal(ok&g.alert,g.recovered)
            assert values['recovered']==g.recovered.sum()
    sky=pd.read_csv(SKY)
    assert sky.length.between(0,49).all()
    assert sky.ra1.between(149,151).all() and sky.dec1.between(2,3).all()


def test_outer_audit():
    t=pd.read_csv(ROWS)
    audit=pd.read_csv(AUDIT)
    v=t.merge(audit,on=['field','arm'],suffixes=('','_check'),validate='one_to_one')
    assert len(v)==260 and not (v.arm=='SEAMS').any()
    assert np.allclose(v.ends_score,v.score)
    assert np.allclose(v.ends_theta,v.theta_check) and np.allclose(v.ends_rho,v.rho_check)
    nonzero=v[v.score>0]
    assert (nonzero.lower_my< -7.68).all() and (nonzero.upper_my>=7.68).all()
    assert np.allclose(np.minimum(nonzero.upper_weight,nonzero.lower_weight),nonzero.score)
    assert nonzero[['upper_i','upper_j','lower_i','lower_j']].nunique(axis=1).eq(4).all()
    for side,truth in [('lower',0),('upper',2)]:
        p=v[v.arm.isin(['ALIGNED','OUTER_ONLY'])]
        assert np.array_equal(p[side+'_truth']==truth,p['ends_'+side+'_true'])


def test_common_cohort():
    r=read(LENGTH_REPORT)
    assert r['sources']==digest(COORD) and r['table']==digest(OUTPUT)
    assert r['matched_short_summaries']==293*4
    t=pd.read_csv(OUTPUT)
    assert len(t)==293*4*4 and not t.duplicated(['field','length','model']).any()
    assert (t.zero+t.one+t.two_plus==t.n).all()
    assert t.groupby('field').n.nunique().eq(1).all()
    assert (t.n<=t.in_band).all() and t.in_band.le(100).all()
    delta=t.sort_values('length').groupby(['field','model'])[['two_plus','three_plus','six_plus','total']].diff()
    assert (delta.fillna(0)>=0).all().all()
    for row in r['results']:
        s=t[(t.model==row['model'])&(t.length==row['length'])]
        for key in ['n','total','zero','one','two_plus','three_plus','six_plus']:
            assert row[key]==s[key].sum()
        assert row['maximum']==s.maximum.max()
    sources=pd.read_csv(COORD)
    assert sources.id.is_unique and sources.classic_id.dropna().is_unique
    assert sources.used.sum()==r['redshifts']


def test_block_resampling():
    from src.link_sensitivity import OUTPUT as summary,draw_counts,rates
    t=pd.read_csv(CALLS,float_precision='round_trip')
    f=pd.read_csv(FIELDS)
    r=read(summary)
    mult,blocks=draw_counts(f,r['draws'])
    assert blocks==r['block_counts'] and sum(blocks)==39 and digest(CALLS)==r['calls']
    for _,g in f.groupby([f.fold,f.x//1088,f.y//3136]):
        assert (np.ptp(mult[:,g.field],axis=1)==0).all()
    samples=np.vstack([np.ones((1,len(f)),int),mult])
    out=rates(f,t,samples)
    for arm,v in r['results'].items():
        key='alert' if arm in ('ORIGINAL','ROTATED') else 'recovered'
        for m in KEYS:
            assert np.isclose(out[m,arm][0],t[(t.method==m)&(t.arm==arm)][key].mean())
        delta=out['ends',arm]-out['sum',arm]
        assert np.isclose(delta[0],v['ends_minus_sum'])
        assert np.allclose(np.quantile(delta[1:],[.025,.975]),v['p025_p975'])


def test_extension_geometry():
    from src.link_followup import continuation,strongest
    for side in [-1,1]:
        u,v,n,d=continuation(2000,6000,168,.84,side)
        assert abs(d)<.016
        assert abs((u-2000)*n[0]*.03+(v-6000-512)*n[1]*.03+d-.84)<1e-10
        assert (v==6000-544 if side==-1 else v==6000+1536+32)
    e=dict(weight=.5,phi=np.deg2rad(178),mx=.31,my=1,sep=.8)
    assert strongest([e],0,np.array([1.,0.]),0.)==(1,.5)
    assert strongest([e],0,np.array([1.,0.]),1.2)==(0,0.)


def test_extension_table():
    from src.link_followup import OUTPUT as ext,SUMMARY,SHIFTS
    x=pd.read_csv(ext)
    meta=read(SUMMARY)
    assert meta['output']==digest(ext) and meta['calls']==digest(CALLS) and meta['input']==digest(ROWS)
    v=pd.read_csv(ROWS).query("arm=='ORIGINAL' and ends_score>0")
    assert set(x.field)==set(v.field)
    for f,g in x.groupby('field'):
        assert set(g.side)=={-1,1}
        for _,a in g.groupby('side'):
            if a.status.iloc[0]=='tested':
                assert a['shift'].tolist()==SHIFTS and a.usable.min()>=.98
                assert (a.support==(a.score>a.cut)).all()
            else:
                assert len(a)==1 and a.support.isna().all()
    for key,s in [('all',x),('alerts',x[x.alert])]:
        a=s.query("status=='tested'")
        assert len(a)==meta[key]['tested']*len(SHIFTS)
        assert a[a['shift']==0].support.sum()==meta[key]['supported']
        assert a[a['shift']!=0].support.sum()==meta[key]['offset_supported']
