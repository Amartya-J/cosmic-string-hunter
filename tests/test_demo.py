from src import demo
def test_portable(tmp_path,monkeypatch):
    monkeypatch.setattr(demo,'OUT',tmp_path)
    demo.main()
    p=tmp_path/'seed-demo'
    d=demo.json.loads((p/'field.json').read_text())
    assert d['kind']=='SIMULATED' and d['result']['hitB']
    assert d['paths']['B']['score']>d['control']['B']['score']
    assert demo.fits.getheader(p/'field.fits')['DATATYPE']=='SIMULATED'
    assert len(demo.pd.read_parquet(p/'pairs.parquet'))==len(d['pairs'])
