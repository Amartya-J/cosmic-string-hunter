"""Count geometrically eligible centers, without rendering or scoring any pixels."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from .base import C, OUT, RES, ROOT, digest, rng, save
from .length066 import cohort, N

PLAN = ROOT/'configs/validation_design.json'
P = json.loads(PLAN.read_text())
LINK = json.loads((ROOT/'configs/links066.json').read_text())
S = C['scale']
MODELS = ['fixed', 'ceiling', 'lp', 'ez']


def counts(inside, along, length, width, clearance=True):
    """Rows are lines and columns are sources. Use panel boundaries [-L/6,L/6)."""
    visible = inside & (width >= C['range_arcsec'][0]) & (width <= C['range_arcsec'][1]) & clearance
    def ends(mask):
        return (mask & (along < -length/6)).any(1) & (mask & (along >= length/6)).any(1)
    lo = np.where(visible, along, np.inf).min(1, initial=np.inf)
    hi = np.where(visible, along, -np.inf).max(1, initial=-np.inf)
    raw, available = inside.sum(1), visible.sum(1)
    return dict(n=len(raw), raw_two=int((raw >= 2).sum()), raw_ends=int(ends(inside).sum()),
                zero=int((available == 0).sum()), one=int((available == 1).sum()),
                two=int((available >= 2).sum()), ends=int(ends(visible).sum()),
                span=int((hi-lo >= P['minimum_span_arcsec']).sum()),
                third_span=int((hi-lo >= length/3).sum()))


def native(c, fields):
    extent = np.array([LINK['width'], LINK['height']])
    size = P['triplet_trials']
    for r in fields.itertuples():
        coords = c[['x','y']].values - [r.x, r.y]
        keep = ((coords >= 0) & (coords < extent)).all(1)
        xy = (coords[keep]-extent/2)*S
        g = rng(P['seed_key'], int(r.field))
        a = np.deg2rad(g.uniform(-LINK['normal_limit_deg'], LINK['normal_limit_deg'], size)) % np.pi
        n = np.column_stack([np.cos(a), np.sin(a)])
        offset = g.uniform(-LINK['offset_px'], LINK['offset_px'], size)*S
        cross = abs(n@xy.T-offset[:, None])
        margin = np.minimum(coords[keep], extent-1-coords[keep])*S
        for model in MODELS:
            w = c[model].values[keep]
            clear = (margin[None,:,:] >= 12*S+abs(n[:,None,:])*w[None,:,None]/2).all(2)
            hit = (w > 0) & (cross <= w/2)
            yield dict(field=r.field, mode='triplet', length=extent[1]*S, model=model,
                       **counts(hit, xy[:,1], extent[1]*S, w, clear))


def pilot_rows(i, center, idx, angles, offsets, sources, cross, along):
    # Deliberately enriched engineering fixtures, including lines with too few centers.
    w = sources.lp.values
    raw = (w > 0) & (cross <= w/2) & (abs(along) <= 60)
    usable = raw & (w >= C['range_arcsec'][0]) & (w <= C['range_arcsec'][1])
    for j, draw in enumerate(idx):
        pos = along[j, usable[j]]
        if not len(pos):
            kind = 'empty'
        elif len(pos) == 1:
            kind = 'single'
        elif pos.min() < -20 and pos.max() >= 20:
            kind = 'ends'
        elif np.ptp(pos) >= 40:
            kind = 'interior'
        else:
            kind = 'compact'
        yield dict(field=i, draw=int(draw), x=center[0], y=center[1],
                   normal_rad=angles[j], offset_arcsec=offsets[j], kind=kind,
                   raw=int(raw[j].sum()), usable=len(pos),
                   raw_ids='|'.join(map(str, sources.id.values[raw[j]])))


def select(pilot):
    result, fields, ids = [], set(), set()
    for kind in ('ends','interior','compact','single','empty'):
        pool = [r for r in pilot if r['kind'] == kind]
        for k in rng(P['seed_key'], 120, len(result)).permutation(len(pool)):
            row = pool[k]
            match = set(row['raw_ids'].split('|')) - {''}
            if row['field'] in fields or ids.intersection(match):
                continue
            result.append(row)
            fields.add(row['field'])
            ids.update(match)
            if sum(r['kind'] == kind for r in result) == 2:
                break
    if len(result) != 10:
        raise ValueError('incomplete pilot')
    return pd.DataFrame(result)


def matched(c, mask, dev, pilot):
    prior = pd.read_csv(RES/'length066.csv').query('length == 120').set_index(['field', 'model'])
    for i, (x,y) in enumerate(dev):
        center = np.array([x+256,y+256])
        g = rng(661301, i)
        a = g.uniform(0, np.pi, N)
        offset = g.uniform(-.75, .75, N)
        n = np.column_stack([np.cos(a), np.sin(a)])
        t = np.column_stack([-np.sin(a), np.cos(a)])
        _, keep = cohort(mask, center, n, t, offset)
        xy = (c[['x','y']].values-center)*S
        near = (abs(xy) <= 61).all(1)
        cross = abs(n[keep]@xy[near].T-offset[keep, None])
        along = t[keep]@xy[near].T
        pilot.extend(pilot_rows(i, center, np.flatnonzero(keep), a[keep], offset[keep],
                                c.loc[near], cross, along))
        for model in MODELS:
            w = c[model].values[near]
            for length in P['length_arcsec']:
                hit = (w > 0) & (cross <= w/2) & (abs(along) <= length/2)
                k = counts(hit, along, length, w)
                old = prior.loc[i, model]
                if length == 120 and (k['n'], k['raw_two']) != (old.n, old.two_plus):
                    raise ValueError('120 arcsec cohort changed')
                yield dict(field=i, mode='matched', length=length, model=model, **k)


def main():
    prev = json.loads((RES/'length066.json').read_text())
    links = json.loads((RES/'links066.json').read_text())
    lock = json.loads((RES/'selection_lock.json').read_text())
    paths = {RES/'length_sources066.csv': prev['sources'], RES/'length066.csv': prev['table'],
             RES/'link_fields066.csv': links['inputs']['link_fields066.csv'],
             OUT/'mask.fits': lock['inputs']['mask.fits'], RES/'splits.json': lock['splits']}
    if any(digest(p) != h for p,h in paths.items()):
        raise ValueError('development input drift')
    c = pd.read_csv(RES/'length_sources066.csv')
    fields = pd.read_csv(RES/'link_fields066.csv')
    mask = fits.getdata(OUT/'mask.fits', memmap=True)
    dev = json.loads((RES/'splits.json').read_text())['dev']
    pilot = []
    df = pd.DataFrame([*native(c, fields), *matched(c, mask, dev, pilot)])
    pilot_csv = RES/'pilot_lines066.csv'
    select(pilot).to_csv(pilot_csv, index=False)
    csv = RES/'opportunity066.csv'
    df.to_csv(csv, index=False)
    group = df.groupby(['mode','length','model'])
    table = group[['n','raw_two','raw_ends','zero','one','two','ends','span','third_span']].sum()
    for key in ['n', 'ends', 'span']:
        table['windows_'+key] = group[key].agg(lambda x: (x > 0).sum())
    print(table.to_string())
    save(RES/'opportunity066.json', dict(plan_sha256=digest(PLAN), rows_sha256=digest(csv),
         pilot_sha256=digest(pilot_csv),
         inputs={p.name:h for p,h in paths.items()}, results=table.reset_index().to_dict('records')))


if __name__ == '__main__':
    main()
