"""Measure finite-source light on ten preselected COSMOS development lines."""
import hashlib
import json
from math import erf, sqrt
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
SCALE = 0.03
PSF_SIGMA = 1.25  # illustrative circular Gaussian, in native pixels
HALF_LIGHT = sqrt(2 * np.log(2))


def duplicated_fraction(offset, width, sigma):
    """Probability that a Gaussian source-plane photon lies in the two-image strip."""
    scale = sqrt(2) * sigma
    return (erf((width / 2 - offset) / scale) - erf((-width / 2 - offset) / scale)) / 2


def render_stamp(sigma, width, normal, offset, phase=(0., 0.), samples=8):
    """Pixel-integrated unit-flux source, convolved once with a normalized PSF proxy."""
    radius = int(np.ceil(7 * sigma + width / 2 + 8))
    y, x = np.mgrid[-radius:radius + 1, -radius:radius + 1]
    x = x - phase[0]
    y = y - phase[1]
    image = np.zeros_like(x)
    nx, ny = normal
    for dx in (np.arange(samples) + .5) / samples - .5:
        for dy in (np.arange(samples) + .5) / samples - .5:
            u, v = x + dx, y + dy
            distance = offset + nx * u + ny * v
            parallel = -ny * u + nx * v
            perpendicular = nx * u + ny * v
            # On the boundary use the mean of the two one-sided limits.
            plus = np.exp(-((perpendicular - width/2)**2 + parallel**2) / (2*sigma**2))
            minus = np.exp(-((perpendicular + width/2)**2 + parallel**2) / (2*sigma**2))
            image += np.where(distance > 0, plus, np.where(distance < 0, minus, (plus+minus)/2))
    image /= samples**2 * 2 * np.pi * sigma**2
    grid = np.arange(-6, 7)
    kernel = np.exp(-.5 * (grid / PSF_SIGMA)**2)
    kernel /= kernel.sum()
    for axis in (0, 1):
        image = np.apply_along_axis(np.convolve, axis, image, kernel, 'same')
    return image


def run(sizes):
    catalog_path = RES / 'length_sources066.csv'
    lines_path = RES / 'pilot_lines066.csv'
    locks = json.loads((RES / 'opportunity066.json').read_text())
    for path, expected in [(lines_path, locks['pilot_sha256']),
                           (catalog_path, locks['inputs'][catalog_path.name])]:
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Changed pilot input: {path.name}')
    catalog = pd.read_csv(catalog_path).merge(sizes[['id','flux_radius']], on='id',
                                              how='left', validate='one_to_one')
    observed = catalog.flux_radius.to_numpy() / HALF_LIGHT
    if not np.isfinite(observed).all() or min(observed) <= PSF_SIGMA:
        raise ValueError('Missing or unresolved radius requires an explicit size model')
    sigma = np.sqrt(observed**2 - PSF_SIGMA**2)
    rows = []
    lines = pd.read_csv(lines_path)
    for line in lines.itertuples():
        nx, ny = np.cos(line.normal_rad), np.sin(line.normal_rad)
        x, y = catalog.x - line.x, catalog.y - line.y
        across = nx*x + ny*y - line.offset_arcsec / SCALE
        along = (-ny*x + nx*y) * SCALE
        for model in ('lp', 'ez'):
            width = catalog[model] / SCALE
            inside = (width > 0) & (abs(across) <= width / 2) & (abs(along) <= 60)
            if model == 'lp':
                ids = set(str(int(v)) for v in catalog.id[inside])
                expected = set(str(line.raw_ids).split('|')) if pd.notna(line.raw_ids) else set()
                if ids != expected:
                    raise ValueError(f'Pilot source IDs changed in field {line.field}')
            # Beyond five sigma of the nearest strip edge, added flux is below 3e-7.
            nearby = (width > 0) & (abs(across) <= width/2 + 5*sigma) & (abs(along) <= 60)
            for i in np.flatnonzero(nearby):
                w, u, s = width.iat[i], across.iat[i], sigma[i]
                fraction = duplicated_fraction(u, w, s)
                phase = np.array([catalog.x.iat[i], catalog.y.iat[i]])
                stamp = render_stamp(s, w, (nx, ny), u, phase - np.rint(phase))
                rows.append(dict(field=line.field, kind=line.kind, model=model,
                                 id=int(catalog.id.iat[i]), center_inside=bool(inside.iat[i]),
                                 width_px=w, offset_px=u, along_arcsec=along.iat[i], sigma_px=s,
                                 extra_flux_fraction=fraction, rendered_extra=float(stamp.sum()-1)))
    table = pd.DataFrame(rows)
    if max(abs(table.rendered_extra - table.extra_flux_fraction)) > .005:
        raise ValueError('Pixel flux differs from the analytic result by over 0.5% of source flux')
    return table


def read_sizes():
    path = ROOT / 'data/processed/clean.parquet'
    expected = json.loads((RES / 'selection_lock.json').read_text())['inputs'][path.name]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError('Changed size catalog')
    return pd.read_parquet(path, columns=['id','flux_radius'])


if __name__ == '__main__':
    run(read_sizes()).to_csv(RES / 'finite_source066.csv', index=False, float_format='%.10g')
