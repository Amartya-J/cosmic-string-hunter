"""Verified, small supporting datasets. No FITS image or pixel downloads."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

from astropy.table import Table

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'cache'
MANIFEST = ROOT / 'manifest.json'
HOST = 'https://irsa.ipac.caltech.edu'
BASE = HOST + '/data/COSMOS/'
TILES = BASE + 'images/acs_mosaic_2.0/tiles/'
POINTINGS = BASE + 'images/acs_2.0/I/'
# World coordinates of tile 066 pixel (3350,10240), zero based. Radius stays
# inside the development band. Never select objects as a function of scores.
CONE = dict(spatial='Cone', objstr='150.03481492 +2.20960420',
            radius=90, radunits='arcsec', outfmt=1)
QUERY = {
    'acs_iphot_sep07':'ra,dec,mag_auto,magerr_auto,flux_radius,flags,mu_class',
    'cosmos_morph_zurich_1':'ra,dec,acs_mag_auto,acs_a_image,acs_b_image,acs_theta_image,acs_clean,acs_unique,acs_overlap,gg,m20,r50',
    'cosmos2020c':'ra,dec,flag_combined,hsc_g_mag_auto,hsc_i_mag_auto,lp_zbest,lp_zpdf_l68,lp_zpdf_u68,lp_type,ez_z_phot',
    'cosmos_deimos':'ra,dec,imag,zspec,qf,q',
    'cosmoswlsc':'ra,dec,zphot,gamma1,gamma2,weight',
    'gaia_dr3_source':'ra,dec,source_id,ref_epoch,pmra,pmdec,phot_g_mean_mag,ruwe',
}
SOURCES = {
    'tiles.html': TILES, 'pointings.html': POINTINGS,
    'acs_v2.txt': BASE+'images/acs_2.0/ACS_INFO_2.0.txt',
    'zcosmosdr3.tbl': BASE+'tables/spectra/zcosmosdr3.tbl',
    'groups_2019.tbl': BASE+'tables/groups/cosmos_galaxy_groups_catalog_Gozaliasl_etal_2019.tbl',
    'groups.tbl': BASE+'tables/groups/xgroups.tbl',
    'deimos_masks.tbl': BASE+'tables/deimos/deimos_masks.tbl',
    'deimos_redshifts.tbl': BASE+'tables/deimos/deimos_redshifts.tbl',
}
CENTERS = {'south_':'150.03481793 +2.15468760', '':CONE['objstr'],
           'north_':'150.03481192 +2.26452078'}
COLUMNS = {}
for prefix, center in CENTERS.items():
    for name, cols in QUERY.items():
        key = prefix+name+'.tbl'
        COLUMNS[key] = cols
        SOURCES[key] = HOST+'/cgi-bin/Gator/nph-query?'+urlencode(
            dict(catalog=name, **{**CONE,'objstr':center}, selcols=cols))


def limit(name):
    return 12_000_000 if name == 'zcosmosdr3.tbl' else 4_000_000


def sha(data):
    return hashlib.sha256(data).hexdigest()

def metadata(path, name):
    data = path.read_bytes()
    info = dict(url=SOURCES[name], bytes=len(data), sha256=sha(data))
    if not data or len(data) > limit(name):
        raise ValueError(f'Invalid response size for {name}')
    if name.endswith('.tbl'):
        t = Table.read(path, format='ascii.ipac')
        columns = [c.lower() for c in t.colnames]
        if not len(t) or not columns:
            raise ValueError(f'Empty table {name}')
        if name in COLUMNS:
            missing = set(COLUMNS[name].split(','))-set(columns)
            if missing:
                raise ValueError(f'{name} missing {missing}')
            # Gator response headers include time and job path. Lock the science
            # rows and schema independently, retaining the first raw hash.
            body = b'\n'.join(x for x in data.splitlines() if not x.startswith(b'\\'))
            info['body_sha256'] = sha(body)
        info.update(rows=len(t), columns=columns)
    if name=='acs_v2.txt' and b'F814W' not in data:
        raise ValueError('Missing ACS documentation')
    if name.endswith('.html') and b'_wht' not in data:
        raise ValueError('Missing archive index')
    return info

def retrieve(name, offline, expected):
    path = CACHE/name
    created = not path.exists()
    if created:
        if offline:
            raise FileNotFoundError(f'{path} missing. Run python datasets/fetch.py')
        tmp = path.with_suffix('.part')
        subprocess.run(['curl','--proto','=https','--proto-redir','=https','-fsSL',
            '--max-filesize',str(limit(name)),'--retry','2','--max-time','75',
            '-o',str(tmp),SOURCES[name]],check=True)
        candidate = tmp
    else:
        candidate = path
    info = metadata(candidate, name)
    key = 'body_sha256' if name in COLUMNS else 'sha256'
    if expected['url'] != info['url'] or expected[key] != info[key]:
        raise ValueError(f'{name} changed. Preserve original manifest and inspect separately.')
    if name.endswith('.tbl'):
        if expected['columns'] != info['columns'] or expected['rows'] != info['rows']:
            raise ValueError(f'Table schema or count changed in {name}')
    if created:
        candidate.chmod(0o444)
        candidate.rename(path)
    return info

def entries(name):
    text = (CACHE/name).read_text()
    found = re.findall(r'<a href="([^"]+\.fits(?:\.gz)?)">[^<]+</a>\s+\d{4}-\d\d-\d\d\s+\d\d:\d\d\s+([\d.]+[KMG])',text)
    return dict(found)

def verify_indices():
    specs = [('tiles.html','acs_tiles.csv',r'acs_I_030mas_(\d{3})_sci\.fits\.gz',81),
             ('pointings.html','acs_pointings.csv',r'acs_I_(\d{6}\+\d{4})_unrot_sci_20\.fits',577)]
    for name, out, pattern, count in specs:
        size = entries(name)
        records = [['archive_key','science_filename','weight_filename','science_size_approx','weight_size_approx']]
        for path,s in sorted(size.items()):
            match = re.fullmatch(pattern,path)
            if match:
                companion = path.replace('_sci','_wht')
                records.append([match[1],path,companion,s,size[companion]])
        if len(records)!=count+1 or len(size)!=2*count:
            raise ValueError(f'Unexpected number of products in {name}: {len(size)}, {len(records)-1}')
        with (ROOT/out).open(newline='') as f:
            if list(csv.reader(f))!=records:
                raise ValueError(f'Index mismatch in {out}')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--offline',action='store_true',help='Verify downloaded cache with no network.')
    args=parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    expected = json.loads(MANIFEST.read_text())
    if set(expected) != set(SOURCES):
        raise ValueError('Inventory drift')
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {n: pool.submit(retrieve, n, args.offline, expected[n]) for n in SOURCES}
        results = {name: job.result() for name, job in jobs.items()}
    verify_indices()
    print('Validated',len(results),'files,',sum(info['bytes'] for info in results.values()),'bytes.')
    for name, info in results.items():
        if 'rows' in info:
            print(name, info['rows'], 'rows')


if __name__ == '__main__':
    main()
