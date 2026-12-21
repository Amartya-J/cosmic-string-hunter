from src.metrics import *
import pytest
def test_clusters():
    g=pd.DataFrame(dict(x=[1,1,2],y=[1,1,2],seed=[11,12,13],recoverA=[True,True,False],recoverB=[True,False,False]))
    s=summary(g)
    assert s['fields']==2 and s['n']==3 and s['delta']==-1
    assert s['delta_ci']==[-.5,0]
    assert summary(g.iloc[:0])['n']==0
def test_saved():
    if not (OUT/'trials.parquet').exists():pytest.skip('requires grid')
    g=pd.read_parquet(OUT/'trials.parquet')
    c=pd.read_csv(RES/'controls.csv',float_precision='round_trip')
    report=tables(g,c)
    assert set(g.role)=={'test' if json.loads((RES/'agreement.json').read_text())['passed'] else 'dev'}
    assert len(g)==750 and len(report['cells'])==15 and report['mock']==999 and report['untouched']==80
    assert all(t['fields']==50 for t in report['cells'])
    assert report['full']['A']-report['full']['just_A']==report['full']['both']
    assert report['full']['B']==report['resolved']['B']
    assert json.loads((RES/'metrics.json').read_text())==json.loads(json.dumps(report,default=lambda a:a.tolist()))
def test_tie_boundary():
    from src.calibration import report
    g=pd.DataFrame(dict(x=np.arange(99),y=0,A=[1]*95+[2]*4,B=np.arange(99),area=1))
    s=report(g,g)
    assert s['A']['alarms']==4 and s['B']['alarms']==4
    assert s['A']['at_boundary']==95
def test_clustered_ci_uses_fields():
    t=pd.DataFrame(dict(x=[1,2],y=[1,2],seed=[1,2],recoverA=[True,False],recoverB=[False,True]))
    a=summary(pd.concat([t]*10))
    assert a['delta_ci']==[-1.,1.] and a['fields']==2 and a['n']==20
def test_figures():
    from src.figures import null_plot
    from xml.etree import ElementTree as ET
    if not (RES/'controls.csv').exists():pytest.skip('requires grid outputs')
    c=pd.read_csv(RES/'controls.csv',float_precision='round_trip')
    m,r=c[c.kind=='SIMULATED'],c[c.kind=='OBSERVED']
    a=json.loads((RES/'calibration.json').read_text())
    assert null_plot(m,r,a)==(RES/'null.svg').read_text()
    assert plot(json.loads((RES/'metrics.json').read_text()))==(RES/'recovery.svg').read_text()
    for path in ['null.svg','recovery.svg']:
        assert ET.parse(RES/path).getroot().tag.endswith('svg')
