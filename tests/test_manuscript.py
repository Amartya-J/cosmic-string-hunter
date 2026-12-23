import json,re,hashlib,pytest
import pandas as pd
from src.base import RES,ROOT,digest

def test_artifact_integrity():
    if not (ROOT/'tools/upstream').exists():
        pytest.skip('fetch optional upstream archives first')
    for entry in json.loads((ROOT/'tools/upstream.json').read_text()):
        path=ROOT/'tools/upstream'/entry['name']
        assert digest(path)==entry['sha256'] and path.stat().st_size==entry['bytes']
def test_paper():
    source=(ROOT/'paper/manuscript.tex').read_text()
    assert len(source.split(r'\begin{abstract}')[1].split(r'\end{abstract}')[0].split())<=250
    assert '??' not in source
    records=pd.read_csv(RES/'filter_counts.csv')
    for r in records.itertuples():
        assert f'& {r.detections:,} & {r.matched} & {r.both} & {r.unmatched:,} & {r.f1:.3f}' in source
    raw=json.loads((RES/'metrics.json').read_text())['full']
    assert all(f"{raw[k]}/{raw['n']}" in source for k in 'AB')
    field=pd.read_csv(RES/'filter_study.csv').query("method=='Peaks' and stage=='check'").nlargest(1,'detections').iloc[0]
    assert f"({field.x},{field.y})" in source
    assert f"{field.detections} positions" in source
    delta=json.loads((RES/'paired_dev.json').read_text())['filtered_minus_peaks']['both']
    assert f"{delta['change']*100:.1f} percentage points" in source
    assert '--'.join(f'{100*v:.1f}' for v in delta['interval']) in source
    figures=re.findall(r'\\includegraphics\[[^]]+\]\{figures/([^}]+)\}',source)
    assert set(figures)=={'field.pdf','recovery.pdf','validation.pdf','regions.pdf','morphology.pdf','length.pdf','linked.pdf'}
    assert all((ROOT/'paper/figures'/f).is_file() for f in figures)
    refs=re.findall(r'\\bibitem\[[^]]+\]\{([^}]+)\}',source)
    calls={x for group in re.findall(r'\\cite[tp]\{([^}]+)\}',source) for x in group.split(',')}
    assert len(refs)==len(set(refs))==11 and set(refs)==calls

    validation=json.loads((RES/'validation_069.json').read_text())
    for c in validation['counts'].values():
        assert ("& {detections:,} & {matched} & {both} & {unmatched:,} & {f1:.3f}".format(**c)) in source
    for group in validation['paired'].values():
        pair=group['both_fraction']
        assert f"{100*pair['delta']:.1f} percentage points" in source
        assert ' to '.join(f'${100*v:+.1f}$' for v in pair['ci95']) in source


def test_long_track_tables():
    s=(ROOT/'paper/manuscript.tex').read_text()
    length=json.loads((RES/'length066.json').read_text())
    for key in ['fixed','ceiling','lp','ez']:
        assert ''.join(f" & {r['two_plus']:,}" for r in length['results'] if r['model']==key) in s
    result=json.loads((RES/'links066.json').read_text())
    for method,name in [('ends','Weaker end'),('sum','Sum')]:
        for arm in ['ALIGNED','OUTER_ONLY']:
            r=result['counts'][method][arm]
            assert f"{name} & {r['localized']} & {r['alerts']} & {r['recovered']}" in s
    assert f"{result['joined']} of the {result['boundary_pairs']}" in s
    e=json.loads((RES/'link_extensions066.json').read_text())['alerts']
    assert e['supported']==0 and e['tested']==7 and 'none of seven testable directions' in s
