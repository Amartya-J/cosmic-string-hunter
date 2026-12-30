"""Cross-check galaxy-light subtraction on the archived crowded development cutout."""
import hashlib

import numpy as np
import pandas as pd

from .finite_source066 import HALF_LIGHT, ROOT, RES

WINDOW = ROOT / 'paper/figures/window.fits'
BLOCK = 4


def gaussian(x, y, p):
    dx, dy, major, minor, angle = p
    u, v = x-dx, y-dy
    a = u*np.cos(angle) + v*np.sin(angle)
    b = -u*np.sin(angle) + v*np.cos(angle)
    return np.exp(-.5*((a/major)**2 + (b/minor)**2))


def fit_stamp(image, x, y, size, free_shape, held_parity=1):
    """Profile out amplitude and a sky plane on alternating 4x4 blocks."""
    yy, xx = np.indices(image.shape)
    blocks = (xx//BLOCK + yy//BLOCK) % 2
    radius = np.hypot(x,y)
    fit = (blocks != held_parity) & (radius <= 4*size)
    design = np.column_stack([np.ones(fit.sum()), x[fit]/size, y[fit]/size])
    xf, yf, data = x[fit], y[fit], image[fit]

    def evaluate(p):
        columns = np.column_stack([design, gaussian(xf, yf, p)])
        coef = np.linalg.lstsq(columns, data, rcond=None)[0]
        residual = data - np.sum(columns * coef, axis=1)
        return float(np.mean(residual**2)), coef

    params = np.array([0., 0., size, size, 0.])
    best, coef = evaluate(params)
    if free_shape:
        step = np.array([.8,.8,size/3,size/3,np.pi/8])
        low = np.array([-3.,-3.,size/3,size/3,-np.inf])
        high = np.array([3.,3.,size*3,size*3,np.inf])
        for _ in range(8):
            for _ in range(20):
                start = best
                for j in range(len(params)):
                    options = []
                    for sign in (-1, 1):
                        trial = params.copy()
                        trial[j] = np.clip(trial[j]+sign*step[j], low[j], high[j])
                        loss, c = evaluate(trial)
                        options.append((loss, trial, c))
                    loss, trial, c = min(options, key=lambda v: v[0])
                    if loss < best:
                        best, params, coef = loss, trial, c
                if best >= start:
                    break
            step /= 2
    background = coef[0] + coef[1]*x/size + coef[2]*y/size
    residual = image - background - coef[3]*gaussian(x, y, params)
    # Images have complete blocks. Keep validation and background blocks wholly in their zones.
    def block_view(a):
        h,w = a.shape
        return a.reshape(h//BLOCK, BLOCK, w//BLOCK, BLOCK)
    mean = block_view(residual).mean(axis=(1,3))
    minimum = block_view(radius).min(axis=(1,3))
    maximum = block_view(radius).max(axis=(1,3))
    unseen = blocks[::BLOCK,::BLOCK] == held_parity
    outer = mean[unseen & (minimum >= 3*size) & (maximum <= 4.5*size)]
    core = mean[unseen & (maximum <= 2*size)]
    median = np.median(outer)
    scatter = 1.4826*np.median(abs(outer-median))
    if scatter <= 0 or len(outer) < 12 or not len(core):
        raise ValueError('Insufficient local reference blocks')
    peak = max(abs(core-median))/scatter
    return dict(peak_residual_mad=float(peak), held_core_blocks=len(core),
                reference_blocks=len(outer), amplitude=coef[3],
                passes=bool(peak <= 5 and coef[3] > 0)), residual


def stamps(image, sizes):
    fields = pd.read_csv(RES/'filter_study.csv')
    row = fields[(fields.stage=='check') & (fields.method=='Peaks')].nlargest(1,'detections').iloc[0]
    if (row.field,row.x,row.y) != (281,2784,4960) or image.shape != (512,512):
        raise ValueError('Unexpected development cutout')
    catalog = pd.read_csv(RES/'length_sources066.csv').merge(sizes[['id','flux_radius']],
                                                           on='id',validate='one_to_one')
    for r in catalog.itertuples():
        cx, cy = r.x-row.x, r.y-row.y
        if not (0 <= cx < 512 and 0 <= cy < 512):
            continue
        size = r.flux_radius/HALF_LIGHT
        reach = int(np.ceil(4.6*size/BLOCK))*BLOCK
        left,right = max(0,int(cx)-reach), min(512,int(cx)+reach)
        bottom,top = max(0,int(cy)-reach), min(512,int(cy)+reach)
        right -= (right-left)%BLOCK
        top -= (top-bottom)%BLOCK
        y,x = np.mgrid[bottom:top,left:right]
        stamp = image[bottom:top,left:right].astype(float)
        if not np.isfinite(stamp).all():
            raise ValueError('Non-finite observed pixels')
        yield r.id,stamp,x-cx,y-cy,size


def run(image, sizes):
    rows, examples = [], {}
    for source_id, stamp, x, y, size in stamps(image, sizes):
        for model in ['catalog_circle','fitted_ellipse']:
            stats, resid = fit_stamp(stamp, x, y, size, model=='fitted_ellipse')
            rows.append(dict(id=source_id, field=281, model=model, **stats))
            if model == 'fitted_ellipse':
                examples[source_id] = (stamp,resid)
    return pd.DataFrame(rows), examples


def load_window():
    from astropy.io import fits
    if hashlib.sha256(WINDOW.read_bytes()).hexdigest() != '14fee0fd83a953ee8c88509b5dc32267dadd301ca87e06e4c8b862d6e1fdf783':
        raise ValueError('Changed archived cutout')
    return fits.getdata(WINDOW)


if __name__ == '__main__':
    from .finite_source066 import read_sizes
    table, _ = run(load_window(), read_sizes())
    table.to_csv(RES/'subtraction066.csv', index=False, float_format='%.10g')
