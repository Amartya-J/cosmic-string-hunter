"""Cross-check locked inputs, raw counts and reporting. No rescanning."""
from .figures import *
from .calibration import report
from .archive import tile,cat,gz
from .grid import lock,agreement
def read(name):
    return json.loads((RES/(name+'.json')).read_text())
def verify():
    s=read('ingest')
    det=read('detection')
    spec=read('lock')
    assert spec['seed']==C['seed']
    assert lock({k:np.asarray(a) for k,a in read('splits').items()})==spec['id']
    m,r,t=[pd.read_parquet(OUT/(k+'.parquet')) for k in ['mock','untouched','trials']]
    c=pd.concat([m,r])
    for name,frame in [('controls',c),('trials',t)]:
        exported=pd.read_csv(RES/f'{name}.csv',float_precision='round_trip')
        pd.testing.assert_frame_equal(frame.reset_index(drop=True),exported,check_exact=True)
    assert set(t.seed)==set(range(30000,30750))
    assert set(m.seed)==set(range(10000,10999))
    assert set(r.seed)==set(range(20000,20080))
    assert t.groupby(['level','split']).size().eq(50).all()
    stats=tables(t,c)
    assert json.loads(json.dumps(stats,default=lambda x:x.tolist()))==read('metrics')
    cal=report(m,r)
    assert json.loads(json.dumps(cal,default=lambda x:x.tolist()))==read('calibration')
    assert agreement(r,m)['checks']==read('agreement')['checks']
    assert plot(stats)==(RES/'recovery.svg').read_text()
    assert null_plot(m,r,cal)==(RES/'null.svg').read_text()
    doc=(ROOT/'docs/methods_paper.md').read_text()
    reg=pd.read_csv(RES/'registration.csv')
    assert len(reg)==30 and np.allclose(np.hypot(reg.dx,reg.dy),reg.offset)
    assert max(reg.offset)<1 and np.isclose(reg.offset.median(),s['registration']['median_px'])
    values=[spec['id'],f"{reg.offset.median():.3f}",f"{reg.offset.max():.3f}",
       f"{abs(reg.dx.median()):.3f}",f"{reg.dy.median():.3f}",f"{s['area_arcmin2']:.4f}",
       str(s['noise']['n']),f"{s['noise']['correlation_factor']:.2f}",f"{read('benchmark')['seconds']:.3f}",
       f"{len(t)}",str(stats['resolved']['fields']),str(len(m)),str(len(r)),str(cal['distinct']),
       f"{stats['test_area_arcmin2']:.4f}",str(det['matched']),str(det['reference']),f"{det['detected']:,}",
       f"{r.npairs.mean():.2f}",f"{m.npairs.mean():.2f}",f"{100*stats['resolved']['delta_rate']:.2f}",
       *[f"{v*100:.2f}" for v in stats['resolved']['delta_ci']],*[f'{v:,}' for v in s['counts'].values()]]
    for k in 'AB':
        values.extend([f"{cal[k]['alarms']}/{len(r)}",f"{cal[k]['alarms_per_arcmin2']:.3f}",
            f"{stats['full'][k]}/{len(t)}",f"{stats['resolved'][k]}/{stats['resolved']['n']}",
            f"{cal[k]['require_strictly_above']:.5f}".rstrip('0').rstrip('.'),
            *[f"{v*100:.2f}" for v in cal[k]['validation_ci']]])
    assert all(v in doc for v in values),[v for v in values if v not in doc]
    assert (t[t.level==100][['recoverA','recoverB']].sum()==0).all()
    assert (stats['full']['both'],stats['full']['just_A'],stats['full']['just_B'])==(2,0,340)
    assert set(C['splittings'])==set(t.split) and set(C['levels'])==set(t.level)
    assert 'Splitting (arcsec)' in plot(stats) and 'Wilson' in plot(stats)
    assert 'Distinct pairs' in null_plot(m,r,cal) and 'Sum of weights' in null_plot(m,r,cal)
    raw=[]
    for p in [tile,cat,gz]:
        if p.exists():
            assert digest(p)==C['inputs'][p.name]['sha256']
            raw.append(p.name)
    return dict(run=spec['id'],verified_raw=raw,table_rows=len(c)+len(t),checked_text_values=len(values),
                computed_figures=['null.svg','recovery.svg'],seed=C['seed'])
if __name__=='__main__':
    audit=verify()
    log('audit',**audit)
