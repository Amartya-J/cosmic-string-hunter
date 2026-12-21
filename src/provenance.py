"""Rebuild a trial from its recorded sky window, seed and configuration."""
import sys
from .grid import *

def replay(data,record):
    x,y=int(record['x']),int(record['y'])
    kw={}
    if 'split' in record:
        kw.update(d=float(record['split']),level=int(record['level']),mixed=bool(record['mixed']))
    elif record['kind']=='SIMULATED':kw.update(mock=True)
    got,a,m,xy,rows,paths,truth=trial(data,(x,y),int(record['seed']),detail=True,**kw)
    for k in ['A','B','sources','npairs']:
        if not np.isclose(got[k],record[k],rtol=1e-9,atol=1e-10):raise ValueError('Replay mismatch '+k)
    w=WCS(fits.getheader(tile),naxis=2)
    pos=xy+[x,y]
    sky=w.all_pix2world(pos,0)
    for i,r in enumerate(rows):
        for j,col in enumerate(['i','j'],1):
            u=r[col]
            r.update({f'fits_x{j}':pos[u,0],f'fits_y{j}':pos[u,1],f'ra{j}':sky[u,0],f'dec{j}':sky[u,1]})
        for method in 'AB':
            r['supports_'+method]=i in paths[method]['indices']
    info=dict(x=x,y=y,kind=got['kind'],tile=C['tile'],xy=xy,pairs=rows,paths=paths,truth=truth,run=got)
    return info,a,m
def main():
    seed=int(sys.argv[1]) if len(sys.argv)>1 else 9
    if seed<10:
        records=json.loads((RES/'benchmark.json').read_text())['records']
    else:
        tab='controls' if seed<30000 else 'trials'
        records=pd.read_csv(RES/f'{tab}.csv',float_precision='round_trip').to_dict('records')
    record=next(r for r in records if r['seed']==seed)
    im,m,fields=load()
    lock(fields)
    info,a,mask=replay((im,m,psfs(im)),record)
    out=OUT/f'seed-{seed}'
    out.mkdir(exist_ok=True)
    w=WCS(fits.getheader(tile),naxis=2).slice((slice(info['y'],info['y']+N),slice(info['x'],info['x']+N)))
    h=w.to_header()
    h['DATATYPE']=info['kind']
    h['ORIGINX']=info['x']
    h['ORIGINY']=info['y']
    fits.writeto(out/'field.fits',a,h,overwrite=True)
    fits.writeto(out/'mask.fits',mask,h,overwrite=True)
    pd.DataFrame(info['pairs']).to_parquet(out/'pairs.parquet')
    save(out/'field.json',info)
    log('replayed',seed=seed,kind=info['kind'],pairs=len(info['pairs']))
if __name__=='__main__':main()
