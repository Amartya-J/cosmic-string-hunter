"""Offline statistical supplement for pilot b939bfd127ee.

Run python -m src.review_statistics. All comparisons use the saved scores and
the original 5% rule. The resampling exercise is diagnostic only.
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from .base import RES, digest, save

DRAWS = 10_000
SEED = 20261221


def discordance_interval(a_only, b_only, n):
    """Conservative 95% interval for P(B only) - P(A only), with paired data."""
    if min(a_only, b_only) < 0 or n < 1 or a_only + b_only > n:
        raise ValueError('invalid discordant pair counts')
    # Two 97.5% Clopper-Pearson intervals cover jointly with probability >= 95%.
    a = binomtest(a_only, n).proportion_ci(confidence_level=.975)
    b = binomtest(b_only, n).proportion_ci(confidence_level=.975)
    return [b.low - a.high, b.high - a.low]


def paired(a, b):
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    if a.shape != b.shape or a.ndim != 1:
        raise ValueError('paired inputs must be equal-length vectors')
    x, y = int((a & ~b).sum()), int((b & ~a).sum())
    n = len(a)
    ci = discordance_interval(x, y, n)
    return dict(n=n, A_only=x, B_only=y, both=int((a & b).sum()),
                neither=int((~a & ~b).sum()), B_minus_A=(y-x)/n, ci95=ci)


def stages(t, cut):
    result = {'trials': len(t), 'distinct_windows': len(t.drop_duplicates(['x', 'y']))}
    for k in 'AB':
        hit = t['hit'+k]
        above = t[k] > cut[k]
        if not above.equals(t['tail'+k] <= .05) or not (above & hit).equals(t['recover'+k]):
            raise ValueError('original tail or recovery mismatch')
        result[k] = dict(localized=int(hit.sum()), above_cut=int(above.sum()),
                         above_cut_without_localization=int((above & ~hit).sum()),
                         localized_below_or_at_cut=int((hit & ~above).sum()),
                         recovered=int((hit & above).sum()))
    return result


def bootstrap_cutoffs(scores, ids, frequency):
    """Reconstruct the strict cutoff from integer multiplicities of whole fields."""
    order = np.argsort(-scores)
    ordered_ids = ids[order]
    out = []
    for batch in np.array_split(frequency, max(1, len(frequency)//250)):
        ranks = np.cumsum(batch[:, ordered_ids], axis=1)
        # (1 + count >= s)/(N+1) <= 1/20 iff s exceeds the kth largest, even at ties.
        k = (ranks[:, -1]+1)//20
        if (k < 1).any():
            raise ValueError('insufficient controls for the 5% rank')
        out.append(scores[order[np.argmax(ranks >= k[:, None], axis=1)]])
    return np.concatenate(out)


def sensitivity(m, v, t):
    ids, fields = pd.factorize(pd.MultiIndex.from_frame(m[['x','y']]), sort=True)
    n = len(fields)
    freq = np.random.default_rng(SEED).multinomial(n, np.full(n,1/n), size=DRAWS)
    out = dict(seed=SEED, draws=DRAWS, fields=n, quantiles=[.025,.5,.975],
               design='Resample sorted mock (x,y) groups jointly for A and B. Keep all '
                      'replicates within each sampled group. Recompute the strict cutoff '
                      'at floor((N+1)/20), holding observed and injected windows fixed.',
               scope='Calibration-only sensitivity ranges conditional on this tile and '
                     'resampling scheme. They omit test and validation sampling uncertainty.')
    for k in 'AB':
        cuts = bootstrap_cutoffs(m[k].to_numpy(), ids, freq)
        def exceedances(s):
            return len(s) - np.searchsorted(np.sort(s), cuts, side='right')
        def quantiles(a):
            return np.quantile(a, out['quantiles']).tolist()
        out[k] = dict(cutoff=quantiles(cuts), alarms=quantiles(exceedances(v[k])),
                      recovered=quantiles(exceedances(t.loc[t['hit'+k],k])))
    return out


def audit():
    t = pd.read_csv(RES/'trials.csv', float_precision='round_trip')
    c = pd.read_csv(RES/'controls.csv', float_precision='round_trip')
    m, v = c[c.kind=='SIMULATED'], c[c.kind=='OBSERVED']
    if (len(c)!=1079 or len(m)!=999 or len(v)!=80 or len(t)!=750
            or not t.role.eq('test').all() or v.duplicated(['x','y']).any()
            or not c.seed.is_unique or not t.seed.is_unique):
        raise ValueError('unexpected pilot data')
    footprints = [set(zip(df.x,df.y)) for df in (m,v,t)]
    if sum(map(len, footprints)) != len(set.union(*footprints)):
        raise ValueError('overlapping partitions')
    prior = json.loads((RES/'metrics.json').read_text())
    if prior['id'] != 'b939bfd127ee':
        raise ValueError('unexpected run')
    cut = {k:float(np.sort(m[k])[-((len(m)+1)//20)]) for k in 'AB'}
    alarm = paired(v.A > cut['A'], v.B > cut['B'])
    alarm['exact_mcnemar_p'] = binomtest(alarm['A_only'],alarm['A_only']+alarm['B_only']).pvalue
    alarm['interpretation'] = 'A test of equality cannot establish equivalence. Define an acceptable difference before a new validation.'
    cells = []
    for cell in prior['cells']:
        g = t[(t.level==cell['level']) & (t.split==cell['split'])]
        if len(g)!=50 or g.duplicated(['x','y']).any():
            raise ValueError('unexpected cell or repeat window')
        data = paired(g.recoverA,g.recoverB)
        if (data['A_only'],data['B_only']) != (cell['just_A'],cell['just_B']):
            raise ValueError('reported cell disagreement')
        cells.append(dict(level=cell['level'], split=cell['split'],
                          previous_delta_ci=cell['delta_ci'], **data))
    return dict(run=prior['id'], inputs={p:digest(RES/p) for p in
                ('trials.csv','controls.csv','metrics.json')},
                cutoff_strictly_above=cut,
                distinct_mock_windows_above_cut={k:len(m[m[k]>cut[k]].drop_duplicates(['x','y']))
                                                for k in 'AB'},
                stages=stages(t,cut), alarm_comparison=alarm,
                interval_scope='Pointwise conservative 95% intervals for B minus A on the '
                               'probability scale. Subtract endpoints of two exact 97.5% '
                               'discordance intervals. Assume independent comparable pairs '
                               'and fixed cutoffs. No simultaneous coverage over cells. '
                               'Do not count the 750 trials as independent windows.',
                degenerate_cells=sum(z['previous_delta_ci'][0]==z['previous_delta_ci'][1]
                                     for z in cells),
                cells=cells, calibration_sensitivity=sensitivity(m,v,t))


if __name__ == '__main__':
    save(RES/'review_statistics.json', audit())
