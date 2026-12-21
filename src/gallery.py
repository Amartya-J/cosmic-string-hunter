"""Portable review of a development window and a replayed injection."""
import io,base64,html
from .fields import *
from .search import stamp

def get_field(name):
    if name=='observed' and tile.exists() and (OUT/'mask.fits').exists():
        d=json.loads((RES/'dev.json').read_text())
        x,y=d['x'],d['y']
        cut=np.s_[y:y+N,x:x+N]
        w=WCS(fits.getheader(tile),naxis=2).slice(cut)
        return d,fits.getdata(tile,memmap=True)[cut],fits.getdata(OUT/'mask.fits',memmap=True)[cut],w
    p=OUT/name
    return json.loads((p/'field.json').read_text()),fits.getdata(p/'field.fits'),fits.getdata(p/'mask.fits'),WCS(fits.getheader(p/'field.fits'))
def line(p):
    angle=np.deg2rad(p['theta'])
    n=np.array([np.cos(angle),np.sin(angle)])
    return N/2+p['rho']/S*n+np.linspace(-N,N,401)[:,None]*n[::-1]*[-1,1]
def stretch(a):
    return np.clip(33+38*np.arcsinh((a-np.nanmedian(a))/max(robust(a),1e-9)),0,255).astype('uint8')
def evidence(d,a,m,k):
    xy=np.array(d['xy'])
    r=d['pairs'][k]
    tree=cKDTree(xy)
    u,l,_=stamp(a,m,xy,r['i'],tree)
    v,h,_=stamp(a,m,xy,r['j'],tree)
    ok=h&l
    u=np.where(ok,u,0)
    v=np.where(ok,v,0)
    scale=max(np.quantile(np.abs([u,v]),.996),1e-10)
    return u,v,u-v,scale
def marks(d,im,method):
    photo=Image.fromarray(stretch(im)).convert('RGBA')
    draw=ImageDraw.Draw(photo)
    p=d['paths'][method]
    path=line(p)
    for u,v in zip(path[::5],path[3::5]):
        draw.line([tuple(u),tuple(v)],fill='#ffbd59',width=2)
    for num,k in enumerate(p['indices'],1):
        a=d['pairs'][k]
        pts=[(a['x1'],a['y1']),(a['x2'],a['y2'])]
        draw.line(pts,fill='#53e0df',width=2)
        for x,y in pts:draw.ellipse((x-8,y-8,x+8,y+8),outline='#53e0df',width=2)
        x,y=pts[0]
        draw.text((x+10,y-16),str(num),stroke_width=2,stroke_fill='black')
    draw.line((22,483,22+2/S,483),fill='white',width=3)
    draw.text((22,464),'2 arcsec',stroke_width=2,stroke_fill='black')
    return photo.convert('RGB')
def png(img):
    f=io.BytesIO()
    img.save(f,format='PNG')
    return 'data:image/png;base64,'+base64.b64encode(f.getvalue()).decode()
def thumbs(u,v,diff,scale):
    for a in [u,v]:
        yield Image.fromarray(np.clip(15+240*a/scale,0,255).astype('uint8'))
    s=np.clip(diff/scale,-1,1)
    yield Image.fromarray(np.stack([255-220*np.maximum(-s,0),255-190*abs(s),255-235*np.maximum(s,0)],axis=-1).astype('uint8'))
def main():
    report=json.loads((RES/'metrics.json').read_text())
    audit=json.loads((RES/'calibration.json').read_text())
    reg=json.loads((RES/'ingest.json').read_text())
    rid=report['id']
    panels=[]
    table=[]
    for name,method,title in [('seed-30012','B','Injected path on a Hubble background'),('observed','A','A chance alignment to inspect')]:
        d,a,m,w=get_field(name)
        p=d['paths'][method]
        if name=='observed':
            target=OUT/'observed'
            target.mkdir(parents=True,exist_ok=True)
            header=w.to_header()
            header['DATATYPE']='OBSERVED'
            fits.writeto(target/'field.fits',a,header,overwrite=True)
            fits.writeto(target/'mask.fits',m,header,overwrite=True)
            save(target/'field.json',d)
        photo=marks(d,a,method)
        photo.save(OUT/f'{name}-map.png')
        cards=''
        for n,k in enumerate(p['indices'],1):
            r=d['pairs'][k]
            flags=', '.join(f for f in ['partial','unresolved','invalid'] if r.get(f)) or 'No automatic flag'
            table.append(dict(run=rid,field=name,kind=d['kind'],method=method,index=k,display=n,flags=flags,
                **{col:r.get(col) for col in ['sep','ratio','corr','weight','fits_x1','fits_y1','fits_x2','fits_y2','ra1','dec1','ra2','dec2']},review=''))
            if r['invalid']:continue
            imgs=''.join(f'<img src="{png(im)}" alt="{label}">' for im,label in zip(thumbs(*evidence(d,a,m,k)),['First','Second','Signed difference']))
            cards+=f"""<div class="pair"><div class="thumbs">{imgs}</div><div><b>{n:02} &nbsp; {r['sep']:.2f}″</b> · flux ratio {r['ratio']:.2f}<br>Correlation {r['corr']:.2f} · {flags}<br><small>Pixel {r['fits_x1']:.1f}, {r['fits_y1']:.1f} ↔ {r['fits_x2']:.1f}, {r['fits_y2']:.1f}</small></div></div>"""
        note='Five of these six supports match injected pairs. The remaining connector illustrates contamination.' if name.startswith('seed') else 'Development example selected for visible pairs. The catalog and injection scans use different source lists. This is not a detection.'
        panels.append(f"""<section><div class="eyebrow">{d['kind']} &nbsp; / &nbsp; METHOD {method} &nbsp; / &nbsp; {name.upper()}</div>
        <h2>{title}</h2><p>{note}</p><div class="grid"><div><img class="sky" src="{png(photo)}" alt="Field with numbered pairs and dashed path"><p>Path score <b>{p['score']:.3f}</b> · Drop without strongest pair <b>{p['drop']:.3f}</b><br>Gold dashes mark the fitted line. Cyan joins the supporting pairs. Pixel origin is zero, with y increasing downward.</p></div><div><small>FIRST &nbsp; / &nbsp; SECOND &nbsp; / &nbsp; SIGNED DIFFERENCE</small>{cards}</div></div></section>""")
    pd.DataFrame(table).to_csv(RES/'review.csv',index=False)
    warnings=''.join(f'<div><img class="sky" src="{png(Image.open(OUT/("crowding-"+g["group"]+".png")))}" alt="Original ACS field and detected peaks"><p><b>{g["local_peaks_on_original"]} peaks</b> · {g["archive_objects"]} reference entries · {g["clean_objects"]} retained<br>Tile origin ({g["x"]}, {g["y"]})</p></div>' for g in json.loads((RES/'crowding.json').read_text()))
    t=report['resolved']
    css="""*{box-sizing:border-box}body{margin:0;background:#08111d;color:#eef6ff;font:16px/1.55 system-ui}main{max-width:1140px;margin:auto;padding:36px 4%}h1,h2{line-height:1.1;letter-spacing:-.035em;margin:12px 0}h1{font-size:clamp(36px,6vw,68px)}h2{font-size:32px}p{color:#bbcad8;max-width:850px}b{color:#f7faff}small,.eyebrow{letter-spacing:.065em;font:12px/1.6 monospace;color:#96b1cc}.eyebrow{color:#64dfdc}section{margin-top:40px;border-top:1px solid #2a3a50;padding-top:30px}.grid{display:grid;grid-template-columns:1fr 1fr;gap:26px}.sky,svg{width:100%;height:auto;display:block;border-radius:8px}svg{margin:20px 0}.pair{display:flex;gap:12px;align-items:center;padding:9px 0;border-bottom:1px solid #2a3a50;font-size:13px}.thumbs{display:flex;gap:3px}.thumbs img{width:clamp(38px,4vw,55px);aspect-ratio:1;image-rendering:pixelated}.pair small{font-size:10px;letter-spacing:0}.metric{padding:16px 20px;background:#102236;border-left:3px solid #5fd7e8}.metric:last-child{border-color:#ffbf6a}.metric strong{display:block;font-size:36px}aside{background:#2a241d;color:#ffddaa;padding:18px;margin:18px 0}a{color:#70dddc}details{margin:18px 0}summary{cursor:pointer}details img{max-width:100%}@media(max-width:850px){.grid{grid-template-columns:1fr}.pair{flex-wrap:wrap}svg{min-width:730px}.scroll{overflow:auto}}"""
    extra=''.join(f'<details><summary>{label}</summary><img alt="{label}" src="{png(Image.open(OUT/(k+".png")))}"></details>' for k,label in [('registration','30 registration checks'),('close','30 close catalog pairs'),('excluded','15 excluded objects')])
    page=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Cosmic String Hunter · Pilot review</title><style>{css}</style><main>
    <div class="eyebrow">COSMOS &nbsp; / &nbsp; ACS 066 &nbsp; / &nbsp; RUN {rid}</div><h1>Cosmic String Hunter</h1>
    <p>Can image similarity help recover simulated straight strings in Hubble images? This pilot found a large difference in recovery, but the methods raised alarms at different rates.</p>
    <section><div class="eyebrow">SIMULATED &nbsp; / &nbsp; {report['full']['n']} INJECTIONS ON {t['fields']} SKY WINDOWS</div><h2>Recovery when at least two pairs resolved</h2>
    <div class="grid"><div class="metric">A · Geometry<strong>{t['A']} / {t['n']}</strong>{t['A_rate']:.1%} recovered</div><div class="metric">B · Geometry + similarity<strong>{t['B']} / {t['n']}</strong>{t['B_rate']:.1%} recovered</div></div>
    <aside>At a nominal 5% target, A flagged {audit['A']['alarms']}/80 untouched windows and B flagged {audit['B']['alarms']}/80. A needed at least 19 supporting pairs to pass, but each injection contained only six. The comparison cannot establish an advantage at equal false-alarm rates.</aside>
    <p>Across all {report['full']['n']} simplified trials the counts were {report['full']['A']} and {report['full']['B']}. The resolved subset shows a difference of {100*t['delta_rate']:.1f} percentage points (95% window bootstrap {100*t['delta_ci'][0]:.1f} to {100*t['delta_ci'][1]:.1f}). The windows cover {report['test_area_arcmin2']:.4f} arcmin² in one tile. The intervals omit field-to-field variation beyond this tile.</p>
    <div class="scroll">{(RES/'recovery.svg').read_text()}{(RES/'null.svg').read_text()}</div><p>Brightness is integrated model flux in units of local pixel scatter. The {audit['n_mock']} mock controls reused {audit['distinct']} distinct blocks. The detector matched 406 of 544 cleaned catalog sources in development. These results describe resolved examples only.</p></section>
    {''.join(panels)}
    <section><div class="eyebrow">OBSERVED &nbsp; / &nbsp; FAILURE ANALYSIS</div><h2>One bright object can produce many peaks</h2><p>Orange circles mark local maxima. Cyan circles mark clean catalog objects. In both calibration examples the detector split extended light into many apparent sources. This can inflate geometric scores.</p><div class="grid">{warnings}</div></section>
    <section><div class="eyebrow">OBSERVED &nbsp; / &nbsp; INPUT QUALITY</div><h2>Registration and selection</h2><p>Median offset {reg['registration']['median_px']:.3f} px · Maximum {reg['registration']['max_px']:.3f} px · {reg['area_arcmin2']:.3f} arcmin² usable · {reg['counts']['uncertainty']:,} retained galaxies.</p>{extra}</section>
    <p>Image credit · NASA/ESA Hubble, COSMOS ACS v2.0 via NASA/IPAC IRSA. <a href="{C['url'].split('tiles/')[0]}">Tile index</a> · <a href="https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html">Catalog definitions</a></p>
    </main></html>"""
    (RES/'Cosmic_String_Review.html').write_text(page)
if __name__=='__main__':main()
