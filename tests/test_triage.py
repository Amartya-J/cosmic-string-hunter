from src.triage import *
def test_review():
    records=json.loads((RES/'triage.json').read_text())
    assert sum(len(r['methods']) for r in records)==7
    for r in records:
        assert 0<r['wide_usable']<=1 and not r['bands']
        path=OUT/"triage"/f"{r['seed']}.png"
        if path.exists():Image.open(path).verify()
        elif tile.exists():raise FileNotFoundError(path)
def test_hook(tmp_path):
    f=tmp_path/'SIMULATED.fits'
    w=WCS(naxis=2)
    w.wcs.ctype=['RA---TAN','DEC--TAN']
    w.wcs.crpix=[20,20]
    fits.writeto(f,np.ones((40,40)),w.to_header())
    assert extra_bands([f],0.,0.)[0]['covered']
