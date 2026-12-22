"""SIMULATED failure cases for the frozen pilot search. No sky data or refitting.

Run python -m src.review_search to reproduce results/review_search.json.
These are counterexamples to invariance and optimality, not effect-size estimates.
"""
from itertools import combinations

import numpy as np
from scipy.spatial import cKDTree

from .base import RES, ROOT, digest, save
from .inject import assess
from .search import S, neighbors, pairs, search, stamp


def collinear(order, weights=None):
    """Four points on an east-west line. Neighbors are computed in arcseconds."""
    points = np.column_stack((np.asarray(order, float), np.zeros(len(order))))
    edges, lengths, angles = neighbors(points)
    rows = []
    for (i, j), sep, phi in zip(edges, lengths, angles):
        x, y = (points[i] + points[j]) / 2
        weight = 1. if weights is None else weights.get((i, j), 0.)
        rows.append(dict(i=int(i), j=int(j), mx=x, my=y, phi=phi, sep=sep, weight=weight))
    return rows


def order_case():
    # Sort explicitly by detection ID so that cKDTree traversal details are immaterial.
    result = []
    for xs in ([-3, -1, 1, 3], [-1, -3, 1, 3]):
        rows = sorted(collinear(xs), key=lambda p: (p['i'], p['j']))
        best = search(rows)['A']
        result.append(dict(x_arcsec=xs, edges=len(rows), geometry_score=best['score']))
    return result


def greedy_case():
    # Use synthetic similarity weights on realisable pair geometry. The endpoints
    # of each positive-weight edge straddle x=0, so they all vote for that bin.
    weights = {(1, 2): 1., (0, 2): .75, (1, 3): .75}
    rows = collinear([-3, -1, 1, 3], weights)
    best = search(rows)['B']
    candidates = [p for p in rows if p['weight'] > 0 and
                  p['phi'] == 0 and abs(p['mx']) <= .09 + .5*p['sep']]
    # Exhaustive oracle for this tiny graph at theta=0, rho=0.
    feasible = []
    for k in range(len(candidates)+1):
        for subset in combinations(candidates, k):
            edges = [(p['i'], p['j']) for p in subset]
            if len({v for edge in edges for v in edge}) == 2*k:
                feasible.append((sum(p['weight'] for p in subset), edges))
    optimum, edges = max(feasible)
    return dict(similarity_score=best['score'], reported_drop=best['drop'],
                exact_at_zero=optimum, disjoint_edges=[list(e) for e in edges])


def mask_case():
    """Change just one invalid pixel six columns from the first rounded center."""
    xy = np.array([[32.4, 32.], [67.4, 32.]])
    y, x = np.mgrid[:96, :96]
    image = sum(np.exp(-((x-u)**2 + (y-v)**2)/8) for u, v in xy)
    mask = np.ones_like(image, dtype=bool)
    mask[32, 38] = False
    result = []
    for value in [0., 100.]:
        image[32, 38] = value
        cut, ok, _ = stamp(image, mask, xy, 0, cKDTree(xy))
        row = pairs(image, mask, xy)[0]
        result.append(dict(masked_pixel=value, accepted=bool(ok[10, 15]),
                           stamp_sample=round(float(cut[10, 15]), 8),
                           correlation=round(float(row['corr']), 8)))
    return result


def offset_case():
    """Same six vertical pairs and same truth, with the vote rows reversed."""
    points, truth, rows = [], [], []
    for k, x in enumerate(np.linspace(-5.04, 5.04, 6)):
        y = .48*3.2 if k == 0 else 0.
        pair = 256 + np.array([[x, y-1.6], [x, y+1.6]]) / S
        points.extend(pair)
        truth.append(dict(points=pair, partial=(k == 0)))
        rows.append(dict(i=2*k, j=2*k+1, mx=x, my=y, sep=3.2, phi=np.pi/2, weight=1.))
    target = dict(theta=90., rho=0., truth=truth)
    out = {}
    for label, ordered in [('grazing_first', rows), ('grazing_last', rows[::-1])]:
        best = search(ordered)
        # assess checks localization and true supports, before any alarm cutoff.
        match = assess(ordered, best, np.asarray(points), target)
        out[label] = {m: dict(score=p['score'], theta_deg=p['theta'], rho_arcsec=p['rho'],
                              supports=match['support'+m], localized=match['hit'+m])
                      for m, p in best.items()}
    return out


def report():
    return dict(kind='SIMULATED', purpose='Frozen implementation counterexamples only',
                sha256={s: digest(ROOT/'src'/s) for s in ('search.py', 'inject.py')},
                order=order_case(), greedy=greedy_case(), mask=mask_case(), tie=offset_case())


if __name__ == '__main__':
    save(RES/'review_search.json', report())
