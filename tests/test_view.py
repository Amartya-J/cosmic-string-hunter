from src.view import *
import pytest,re
def test_gallery():
    p=RES/'Cosmic_String_Review.html'
    if not p.exists():pytest.skip('needs gallery')
    s=p.read_text()
    images=re.findall('src="data:image/png;base64,([^"]+)"',s)
    assert len(images)==31
    for b in images: Image.open(io.BytesIO(base64.b64decode(b))).verify()
    assert len(pd.read_csv(RES/'review.csv'))==8 and 'SIMULATED' in s and 'OBSERVED' in s
def test_geometry_zoom():
    if not (OUT/'seed-30012').exists():pytest.skip('needs portable example')
    d,a,m,w=get_field('seed-30012')
    for step in (1,2):
        f=sky(d,a,m,w,'B',step,focus=[0,511])
        im=f.data[0]
        for y,x in [(0,0),(-1,0),(0,-1),(-1,-1),(64,72)]:
            ra,dec=im.customdata[y,x]
            px,py=w.all_world2pix(ra,dec,0)
            assert abs(px-im.x[x])<1e-5 and abs(py-im.y[y])<1e-5
        assert f.layout.xaxis.range[0]==-.5 and f.layout.yaxis.range[0]==511.5
        assert len(f.data)==5+len(d['paths']['B']['indices'])
    u,v,diff,s=evidence(d,a,m,112)
    assert np.allclose(diff,u-v) and s>0
def test_tags(tmp_path):
    p=tmp_path/'tags.jsonl'
    tag(p,'example','A',0,'blend')
    assert json.loads(p.read_text())['label']=='blend'
def test_app():
    if not (OUT/'seed-30012').exists():pytest.skip('needs portable example')
    from streamlit.testing.v1 import AppTest
    at=AppTest.from_file(str(ROOT/'app/explorer.py'),default_timeout=30).run()
    assert not at.exception and len(at.tabs)==4
    at.toggle[0].set_value(True).run()
    assert not at.exception
    at.sidebar.radio[0].set_value('A').run()
    assert not at.exception
    if tile.exists() or (OUT/'observed/field.json').exists():
        at.sidebar.selectbox[0].select('observed').run()
        assert not at.exception
