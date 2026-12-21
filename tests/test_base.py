import pytest,yaml
from src.base import *
def test_config(tmp_path):
    f=tmp_path/'bad'
    f.write_text(yaml.safe_dump(dict(C,margin_arcsec=1)))
    with pytest.raises(ValueError): config(f)
def test_random():
    assert rng(2).random()==rng(2).random()!=rng(3).random()
def test_io(tmp_path):
    f=tmp_path/'a'
    save(f,{'v':3})
    assert json.loads(f.read_text())['v']==3
    b=tmp_path/'b'
    sha=digest(f)
    seal(f,b)
    assert digest(b)==sha and not b.stat().st_mode&0o222
    with pytest.raises(FileExistsError): seal(f,b)
