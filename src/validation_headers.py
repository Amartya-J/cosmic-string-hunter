"""Check proposed COSMOS footprints using only the initial FITS headers."""
import io
import json
import re
import subprocess
import zlib
from itertools import combinations
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from .base import RAW, RES, ROOT, digest, save

PLAN = ROOT/'configs/validation_design.json'
CACHE = RAW/'header_audit'
URL = 'https://irsa.ipac.caltech.edu/data/COSMOS/images/acs_mosaic_2.0/tiles/'


def read_header(tile, kind):
    name = f'acs_I_030mas_{tile}_{kind}.fits.gz'
    body, head = [CACHE/f'{tile}_{kind}.{s}' for s in ('gz', 'h')]
    if not body.exists():
        subprocess.run(['curl', '-fsSL', '--range', '0-32767', '--max-filesize', '32768',
                        '--max-time', '45', '--retry', '1', '-D', str(head),
                        URL+name, '-o', str(body)], check=True)
    reply = head.read_text().lower()
    if (not re.search(r'http/\S+ 206\b', reply) or body.stat().st_size != 32768
            or not re.search(r'content-range: bytes 0-32767/\d+', reply)):
        raise ValueError('unexpected HTTP range')
    buf = zlib.decompressobj(31).decompress(body.read_bytes(), 2880*1024)
    h = fits.Header.fromfile(io.BytesIO(buf))
    if (h['OBJECT'] != name.split('.')[0].upper()+'[1/1]' or h['FILTER2'] != 'F814W'
            or (h['NAXIS1'], h['NAXIS2']) != (20480, 20480)):
        raise ValueError('header identity')
    return WCS(h, naxis=2), digest(body)


def gaps(centers, proposed):
    out = {}
    for a, b in combinations(centers, 2):
        if a in proposed or b in proposed:
            gap = centers[a].separation(centers[b]).arcsec - 882
            if not np.isfinite(gap) or gap <= 5:
                raise ValueError(f'overlap or insufficient gap {a}-{b} {gap}')
            out[a+'-'+b] = round(float(gap), 3)
    return out


def main():
    plan = json.loads(PLAN.read_text())
    CACHE.mkdir(parents=True, exist_ok=True)
    centers = {k: SkyCoord(*v, unit='deg') for k, v in plan['previous'].items()}
    points = np.array(np.meshgrid(*[np.linspace(0, 20479, 5)]*2)).reshape(2, -1).T
    candidates = {}
    for role in ('calibration', 'validation'):
        for key in plan[role]:
            if key in centers:
                raise ValueError('reused sky')
            w, sci = read_header(key, 'sci')
            v, wht = read_header(key, 'wht')
            delta = np.linalg.norm(v.all_world2pix(w.all_pix2world(points, 0), 0)-points, axis=1)
            center = w.pixel_to_world(10239.5, 10239.5).icrs
            edge = w.pixel_to_world([-.5, 20479.5]*2, [-.5, -.5, 20479.5, 20479.5])
            radius = center.separation(edge).arcsec.max()+5
            if not np.isfinite([radius, delta.max()]).all() or delta.max() > .01 or radius > 441:
                raise ValueError('WCS or radius')
            centers[key] = center
            candidates[key] = dict(role=role, center_icrs_deg=[center.ra.deg, center.dec.deg],
                                   padded_radius_arcsec=radius, max_grid_error_px=delta.max(),
                                   sha256_first_32768_bytes=dict(sci=sci, wht=wht))
    distances = gaps(centers, candidates)
    capacity = len(range(64, 20448-511, 544))*len(range(64, 20448-1535, 1568))
    save(RES/'validation_headers.json',
         dict(plan_sha256=digest(PLAN), archive=URL, candidates=candidates,
              gap_arcsec=distances, minimum_gap_arcsec=min(distances.values()),
              grid_per_tile_before_masks=capacity,
              validation_before_masks=capacity*len(plan['validation'])))


if __name__ == '__main__':
    main()
