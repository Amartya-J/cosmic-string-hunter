import json
import numpy as np
import pandas as pd
import pytest
from src.flux_probe import SPEC,RES,ROOT,profile,scene,summarize,digest


def test_controlled_gaussian():
    region,model=profile(np.array([105.3,85.2]),2.7,.45)
    assert region==(slice(65,106),slice(85,126))
    assert np.isclose(model.sum(),.45) and np.all(model>=0)
    with pytest.raises(ValueError):
        scene(100,None,None,None,False)


def test_injected_table():
    bench=json.loads((RES/'flux_benchmark.json').read_text())
    assert len(bench['seconds'])==10 and min(bench['seconds'])>0
    assert bench['estimated_seconds']<SPEC['runtime_limit_s']
    for p,h in bench['hashes'].items():
        path=ROOT/p
        if path.name=='mask.fits' and not path.exists():
            continue
        assert digest(path)==h
    t=pd.read_csv(RES/'flux_probe.csv',float_precision='round_trip')
    assert len(t)==500 and set(t.kind)=={'SIMULATED'}
    assert not t.duplicated(['field','sep_px']).any()
    assert (t.groupby('field')[['x','y','flux','sigma','truth_flux']].nunique()==1).all().all()
    assert np.allclose(np.hypot(t.dx,t.dy),t.sep_px)
    assert t[t.sep_px==0].ring.max()<=1
    assert t.groupby('sep_px').size().tolist()==[100]*5
    assert t.drop_duplicates('field')[['tile_x','tile_y']].values.tolist()==json.loads(
        (RES/'splits.json').read_text())['dev'][:100]
    assert summarize(t)==json.loads((RES/'flux_summary.json').read_text())


def test_expanded_coverage():
    manifest=json.loads((ROOT/'datasets/supplement.json').read_text())
    assert len(manifest)==14
    main=pd.read_csv(RES/'fit_counterparts.csv')
    extra=pd.read_csv(RES/'fit_supplement.csv')
    assert extra.id.is_unique and set(extra.id)==set(main.id[main.cone=='outside'])
    assert set(extra.file)<=set(manifest) and extra.margin.min()>=1
    keep=extra[extra.status=='unique']
    assert keep.distance_arcsec.max()<=.5 and not keep.duplicated(['match_ra','match_dec']).any()
    unique=set(keep.id)|set(main.id[main.cosmos2020c.str.isdigit()])
    assert len(unique)==426
    pairs=pd.read_csv(RES/'fit_pair_coverage.csv')
    two=pairs.id1.isin(unique)&pairs.id2.isin(unique)
    assert two.sum()==11 and not two[pairs.arcsec<=1].any()


def test_row_reversal():
    table=pd.read_csv(RES/'review_order.csv')
    assert len(table)==400
    assert not table.duplicated(['field','method','version']).any()
    assert table.field.min()==0 and table.field.max()==99
    assert ((table.theta!=table.reverse_theta)|(table.rho!=table.reverse_rho)).equals(table.line_changed)
    candidate=table[table.version=='candidate']
    assert len(candidate)==200 and not candidate[['score_changed','line_changed']].any().any()


def test_noise_provenance():
    report=json.loads((RES/'review_noise.json').read_text())
    assert sum(report['centers'].values())+report['outside']==report['total']==499
    assert report['centers']['test']==82 and report['centers']['untouched']==24
    if (ROOT/'data/processed/mask.fits').exists():
        from src.review_noise import audit
        assert report==audit()
