"""Fit a photometric rule on 100 development windows and apply it once to the other 193."""
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from .base import C, OUT, RES, ROOT, digest, log, rng, save
from .development import N, assign, local, measure, sources, tile
from .filter_study import brightness
from .weight_archive import IMAGE, RECORD, verify

CONFIG = ROOT/'configs/selection_066.json'
SPEC = json.loads(CONFIG.read_text())
LOCK = RES/'selection_lock.json'
RADII = SPEC['aperture_radii_px']
V, U = np.mgrid[-12:13,-12:13]
D2 = U**2 + V**2
INNER, OUTER = SPEC['sky_annulus_px']
RING = (D2 >= INNER**2) & (D2 <= OUTER**2)


def alignment(science, weight):
    for header, kind in [(science, 'SCI'), (weight, 'WHT')]:
        if ((header['NAXIS1'], header['NAXIS2']) != (20480, 20480) or
                header['FILTER2'] != 'F814W' or
                header['OBJECT'] != f'ACS_I_030MAS_066_{kind}[1/1]'):
            raise ValueError('unexpected tile, filter or shape')
    xy = np.array(np.meshgrid(*([np.linspace(0,20479,5)] * 2))).reshape(2,-1).T
    sky = WCS(science,naxis=2).all_pix2world(xy,0)
    mapped = WCS(weight,naxis=2).all_world2pix(sky,0)
    delta = float(np.linalg.norm(mapped-xy,axis=1).max())
    if not np.isfinite(delta) or delta > .01:
        raise ValueError('weight map misaligned')
    return delta


def inputs():
    verify(IMAGE,IMAGE.name)
    if digest(tile) != C['inputs'][tile.name]['sha256']:
        raise ValueError('science data changed')
    if digest(RES/'splits.json') != json.loads((RES/'lock.json').read_text())['splits']:
        raise ValueError('split changed')
    reg = json.loads((RES/'ingest.json').read_text())['registration']
    if not reg['pass'] or not reg['median_px'] < 1 or reg['n'] < 30:
        raise ValueError('failed registration')
    dev = json.loads((RES/'splits.json').read_text())['dev']
    if (len(dev) != 293 or SPEC['fit'] != 100 or SPEC['check'] != 193
            or any(x < 0 or x+N > 6700 for x,y in dev)
            or cKDTree(dev).query_pairs(N+24,p=np.inf)):
        raise ValueError('unsafe development partition')
    return dev, alignment(fits.getheader(tile),fits.getheader(IMAGE))


def photometry(a, good, w, xy):
    """Measure local excess and relative aperture noise without using catalog labels."""
    x, y = np.rint(xy).astype(int).T
    if ((x < 12) | (y < 12) | (x >= a.shape[1]-12) | (y >= a.shape[0]-12)).any():
        raise ValueError('aperture crosses window')
    idx = y[:,None,None]+V, x[:,None,None]+U
    val, weight = a[idx].astype(float), w[idx].astype(float)
    valid = good[idx] & np.isfinite(val) & np.isfinite(weight) & (weight > 0)
    sky = np.array([np.median(b[k & RING]) if (k & RING).sum() >= 60 else np.nan
                    for b,k in zip(val,valid)])
    result = {}
    for radius in RADII:
        disc = D2 <= radius**2
        ok = valid[:,disc].all(1) & np.isfinite(sky)
        flux = val[:,disc].sum(1) - sky * disc.sum()
        variance = np.full(len(xy),np.nan)
        variance[ok] = (1/weight[ok][:,disc]).sum(1)
        result[radius] = np.column_stack([np.where(ok,flux,np.nan), np.sqrt(variance)])
    return result


def extract(ids, dev, images, tables):
    im, mask, weight = images
    clean, ref, baseline = tables
    for i in ids:
        x, y = dev[i]
        s = np.s_[y:y+N, x:x+N]
        a, m, w = im[s], mask[s].astype(bool), weight[s]
        good = m & np.isfinite(w) & (w > 0)
        lost = int((m & ~good).sum())
        original = sources(a,m,'Photutils')
        keep = brightness(a,m,original) >= 2
        det = sources(a,good,'Photutils') if lost else original
        truth = clean[clean.x.between(x+12,x+N-13) & clean.y.between(y+12,y+N-13)]
        xy = truth[['x','y']].values - [x,y]
        full = local(ref,x,y)
        old = measure(original[keep],full,xy)
        if any(old[k] != baseline.at[i,k] for k in old):
            raise ValueError(f'baseline replay mismatch in {i}')
        rec = dict(field=i,x=x,y=y,masked=lost,usable=int(good.sum()),
                   median_weight=float(np.median(w[good])))
        data = dict(meta=rec,xy=xy,det=det,full=full,mag=truth.mag_auto.to_numpy(),
                    base=old,original=original[keep],
                    legacy=brightness(a,good,det),reflegacy=brightness(a,good,xy),
                    photo=photometry(a,good,w,det),
                    refphoto=photometry(a,good,w,xy))
        if i < SPEC['fit']:
            trial = rng(SPEC['seed_stream'],i).integers(48,N-48,(128,2))
            blank = trial[cKDTree(full).query(trial)[0] > SPEC['blank_spacing_px']][:32]
            data['blank'] = photometry(a,good,w,blank)
        if i % 40 == 0:
            log('photometry',field=i)
        yield data


def calibration(fields, radius):
    ratios, blank = [], []
    for f in fields:
        flux = f['refphoto'][radius][:,0]
        mag = f['mag']
        faint = (mag >= 25) & (mag <= 26) & np.isfinite(flux)
        ratios.extend(flux[faint] * 10**(0.4*(mag[faint]-26)))
        a, scale = f['blank'][radius].T
        blank.extend((a / scale)[np.isfinite(scale)])
    if len(blank) < 500 or len(ratios) < 50:
        raise ValueError('insufficient fit sample')
    noise = 1.4826 * np.median(np.abs(blank-np.median(blank)))
    flux26 = np.median(ratios)
    if not (np.isfinite([noise,flux26]).all() and min(noise,flux26)>0):
        raise ValueError('invalid calibration')
    return dict(radius=radius,noise=float(noise),flux26=float(flux26),
                blanks=len(blank),faint=len(ratios))


def selected(photo, rule, use_weight=True):
    flux, scale = photo[rule['radius']].T
    ok = np.isfinite(flux) & np.isfinite(scale) & (scale > 0)
    ok &= flux >= rule['fraction'] * rule['flux26']
    if use_weight:
        ok &= flux >= rule.get('snr',SPEC['minimum_snr']) * rule['noise'] * scale
    return ok


def recovered(xy, det):
    match = assign(xy,det)
    return {(i,j) for i,j in cKDTree(xy).query_pairs(1.6/C['scale'])
            if i in match and j in match and np.linalg.norm(xy[i]-xy[j])*C['scale'] >= .2}


def compare(f, rule):
    keep = selected(f['photo'],rule)
    flux_only = selected(f['photo'],rule,False)
    common = selected(f['refphoto'],rule)
    if 'snr' in rule:
        previous = SPEC['extension']['previous_cut']
        keep &= f['legacy'] >= previous
        flux_only &= f['legacy'] >= previous
        common &= f['reflegacy'] >= previous
    det = f['det'][keep]
    xy = f['xy']
    old = recovered(xy,f['original'])
    new = recovered(xy,det)
    return dict(**f['meta'], **measure(det,f['full'],xy),
                retained=len(old & new),snr_rejected=int((flux_only & ~keep).sum()),
                **{'base_'+k:v for k,v in f['base'].items()},
                **{'common_'+k:v for k,v in measure(det,f['full'],xy[common]).items()})


def summary(table, prefix=''):
    values = {name:int(table[prefix+name].sum()) for name in
              ('selected','detections','matched','unmatched','close','both')}
    n,d,m = [values[k] for k in ('selected','detections','matched')]
    values.update(recall=m/max(n,1),fraction=m/max(d,1),f1=2*m/max(n+d,1))
    return values


def choose(grid):
    allowed = [row for row in grid if row['recall'] >= SPEC['minimum_recall']
               and row['retention'] >= SPEC['minimum_retained_pair_fraction']]
    if not allowed:
        raise ValueError('no rule meets fitting constraints')
    return max(allowed,key=lambda r:(r['f1'],r['retention'],-r['radius'],-r['fraction_cut'],-r.get('snr',0)))


def fit(fields):
    if [f['meta']['field'] for f in fields] != list(range(100)):
        raise ValueError('fit must use only the first 100 development windows')
    grid = []
    for radius in RADII:
        scale = calibration(fields,radius)
        for fraction in SPEC['flux_fractions']:
            rule = dict(**scale,fraction=fraction)
            rows = pd.DataFrame(compare(f,rule) for f in fields)
            grid.append(dict(**scale,fraction_cut=fraction,**summary(rows),
                             retention=float(rows.retained.sum()/rows.base_both.sum())))
    strict = pd.read_csv(RES/'selection_strict.csv',float_precision='round_trip')
    pd.testing.assert_frame_equal(strict,pd.DataFrame(grid),check_exact=True)
    if any(r['recall'] >= SPEC['minimum_recall'] and
           r['retention'] >= SPEC['minimum_retained_pair_fraction'] for r in grid):
        raise ValueError('unexpected success in the original grid')
    grid = []
    for radius in RADII:
        scale = calibration(fields,radius)
        for snr in SPEC['extension']['minimum_snr']:
            for fraction in SPEC['extension']['flux_fractions']:
                rule = dict(**scale,fraction=fraction,snr=snr)
                rows = pd.DataFrame(compare(f,rule) for f in fields)
                grid.append(dict(**scale,snr=snr,fraction_cut=fraction,**summary(rows),
                                 retention=float(rows.retained.sum()/rows.base_both.sum())))
    pd.DataFrame(grid).to_csv(RES/'selection_grid.csv',index=False)
    result = choose(grid)
    rule = dict(radius=result['radius'],fraction=result['fraction_cut'],snr=result['snr'],
                flux26=result['flux26'],noise=result['noise'])
    lock = dict(rule=rule,code=digest(ROOT/'src/selection.py'),config=digest(CONFIG),
                splits=digest(RES/'splits.json'),inputs={p.name:digest(p) for p in
                [OUT/'mask.fits',OUT/'clean.parquet',OUT/'reference.parquet',RECORD]})
    if LOCK.exists() and json.loads(LOCK.read_text()) != lock:
        raise ValueError('selection lock drift')
    save(LOCK,lock)
    log('frozen',**result)
    return rule


def main():
    dev, delta = inputs()
    images = [fits.getdata(p,memmap=True) for p in [tile,OUT/'mask.fits',IMAGE]]
    baseline = pd.read_csv(RES/'filter_study.csv').query("method == 'Photutils' and cut == 2")
    tables = [pd.read_parquet(OUT/name) for name in ['clean.parquet','reference.parquet']]
    tables.append(baseline.set_index('field'))
    training = list(extract(range(100),dev,images,tables))
    rule = fit(training)
    check = extract(range(100,len(dev)),dev,images,tables)
    df = pd.DataFrame(compare(f,rule) for f in check)
    df['kind'],df['role'] = 'OBSERVED','dev'
    df.to_csv(RES/'selection_check.csv',index=False)
    report = dict(tile='066',max_wcs_delta_px=delta,fields=len(df),
                  lost_pixels=int(df.masked.sum()),usable_pixels=int(df.usable.sum()),
                  snr_rejected=int(df.snr_rejected.sum()),retained_pairs=int(df.retained.sum()),
                  baseline=summary(df,'base_'),fixed=summary(df),common=summary(df,'common_'))
    save(RES/'selection_summary.json',report)
    log('selection',**report)


if __name__ == '__main__':
    main()
