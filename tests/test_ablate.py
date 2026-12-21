from src.fields import *
def test_development_only():
    t=pd.read_csv(RES/'ablation.csv')
    sets=json.loads((RES/'splits.json').read_text())
    assert set(zip(t.x,t.y))<=set(map(tuple,sets['dev']))
    assert (t.groupby('seed').variant.nunique()==4).all() and len(t)==120
    md=(RES/'ablations.md').read_text()
    for name,g in t.groupby('variant'):
        assert f'| {name} | {g.hit.sum()}/30 |' in md and f'{g.score.mean():.3f}' in md
