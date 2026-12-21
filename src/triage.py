"""Review untouched validation alarms, never promote them to discoveries."""
from .gallery import *
def extra_bands(paths,ra,dec):
    out=[]
    for path in paths:
        w=WCS(fits.getheader(path),naxis=2)
        x,y=w.all_world2pix(ra,dec,0)
        im=fits.getdata(path,memmap=True)
        inside=0<=x<im.shape[1] and 0<=y<im.shape[0]
        out.append(dict(file=path.name,x=float(x),y=float(y),covered=bool(inside)))
    return out
def main():
    t=pd.read_parquet(OUT/'untouched.parquet')
    limits=json.loads((RES/'calibration.json').read_text())
    im=fits.getdata(tile,memmap=True)
    w=WCS(fits.getheader(tile),naxis=2)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    dest=OUT/'triage'
    dest.mkdir(exist_ok=True)
    md=['# OBSERVED · validation alarm checklist','','These windows measure false alarms. No surviving astrophysical candidates have been established. Each context panel spans up to 1,024 pixels. The inner square is the searched window.']
    results=[]
    for row in t.itertuples():
        methods=[k for k in 'AB' if getattr(row,k)>limits[k]['require_strictly_above']]
        if not methods:continue
        x,y=row.x,row.y
        xx,yy=max(x-256,0),max(y-256,0)
        s=np.s_[yy:y+768,xx:x+768]
        pic=Image.fromarray(stretch(im[s])).convert('RGB')
        draw=ImageDraw.Draw(pic)
        draw.rectangle([x-xx,y-yy,x+N-xx,y+N-yy],outline='#ffbd59',width=2)
        pic.save(dest/f'{row.seed}.png')
        ra,dec=w.all_pix2world(x+256,y+256,0)
        bands=extra_bands(sorted((ROOT/'data/bands').glob('*.fits')),ra,dec)
        share=mask[s].mean()
        results.append(dict(seed=row.seed,x=x,y=y,methods=methods,wide_usable=share,bands=bands))
        md.extend(['',f"## Window {row.seed} · {', '.join(methods)}",'',f'Center ({float(ra):.7f}°, {float(dec):.7f}°). Wider usable fraction {share:.3f}. Independent files checked for center coverage {len(bands)}.', '',
            f'[Wider field](../data/processed/triage/{row.seed}.png) · Replay with `python -m src.provenance {row.seed}`','',
            '- [ ] Inspect diffuse light, split galaxies and mask edges.',
            '- [ ] Check for a physical pair, foreground lens or repeated detector artifact.',
            '- [ ] Verify independent exposures and colors or spectra.',
            '- [ ] Freeze the path and predict continuation before opening new data.'])
    save(RES/'triage.json',results)
    (RES/'triage.md').write_text('\n'.join(md)+'\n')
if __name__=='__main__':main()
