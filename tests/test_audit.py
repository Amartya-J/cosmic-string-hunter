from src.audit import *
import pytest
def test_release():
    if not (OUT/'trials.parquet').exists():pytest.skip('needs release data')
    v=verify()
    assert v['table_rows']==1829
    if tile.exists():assert len(v['verified_raw'])==3
