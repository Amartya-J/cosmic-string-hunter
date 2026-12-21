from .ingest import *
from .search import pairs,search,neighbors,project,S

N=512
def regions(mask):
    fields={}
    for role,start in zip(['dev','cal','test'],[64,6976,13888]):
        a=[]
        for x in range(start,start+12*544,544):
            for y in range(64,20000,544):
                if y+N>mask.shape[0]:continue
                if mask[y:y+N,x:x+N].mean()>=.98:a.append((x,y))
        fields[role]=np.asarray(a,int)[rng(81,start).permutation(len(a))].reshape(-1,2)
    validate(fields)
    return fields
def validate(fields):
    if set(fields)!={'dev','cal','test'}:raise ValueError('split roles')
    if any(len(a)==0 for a in fields.values()):raise ValueError('empty split')
    xy=np.vstack(list(fields.values()))
    if cKDTree(xy).query_pairs(N+24,p=np.inf):raise ValueError('overlap or inadequate buffer')
    for k,lo,hi in [('dev',0,6700),('cal',6850,13600),('test',13750,20480)]:
        if fields[k][:,0].min()<lo or (fields[k][:,0]+N).max()>hi:raise ValueError('crossing boundary')
def detect(im,mask):
    """Matched smoothing and distinct maxima with 7-pixel nonmaximum suppression."""
    good=(mask>0)&np.isfinite(im)
    if not good.any():return np.empty((0,2))
    a=ndi.gaussian_filter(np.where(good,im,0).astype('f4'),1.3)
    b=a[::4,::4][good[::4,::4]]
    if not len(b):return np.empty((0,2))
    med=np.median(b)
    threshold=med+4.5*robust(b)
    y,x=np.nonzero((a>threshold)&good&(a==ndi.maximum_filter(a,7)))
    pts=[]
    for i,j in zip(x,y):
        if min(i,j,im.shape[1]-1-i,im.shape[0]-1-j)<12 or not good[j-4:j+5,i-4:i+5].all():continue
        w=np.maximum(a[j-3:j+4,i-3:i+4]-med,0)
        dy,dx=ndi.center_of_mass(w)
        pts.append((i+dx-3,j+dy-3))
    return np.array(pts).reshape(-1,2)
def load():
    if not json.loads((OUT/'registration.json').read_text())['pass']:raise ValueError('registration')
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    return im,mask,regions(mask)
def reference():
    im,mask,sets=load()
    t=pd.read_parquet(OUT/'clean.parquet')
    w=WCS(fits.getheader(tile),naxis=2)
    counts=np.zeros(5,int)
    hist=np.zeros((5,3),int)
    for x,y in sets['dev'][:100]:
        p=t[t.x.between(x+12,x+N-13)&t.y.between(y+12,y+N-13)]
        xy=p[['x','y']].values-[x,y]
        a=im[y:y+N,x:x+N]
        m=mask[y:y+N,x:x+N]
        found=detect(a,m)
        dist,idx=cKDTree(found).query(xy)
        matched=dist<=3
        counts+=[len(p),len(found),matched.sum(),len(set(idx[matched])),1]
        ij,sep,_=neighbors(xy*S)
        for (i,j),d in zip(ij,sep):
            # Ambiguous single-peak cases, not a physical blend identification.
            k=np.searchsorted([.4,.8,1.6,3.2],d)
            n=len({idx[u] for u in (i,j) if matched[u]})
            hist[k,n]+=1
    report=dict(dev_fields=counts[4],reference=counts[0],detected=counts[1],matched=counts[2],unique_matches=counts[3],
        completeness=counts[3]/counts[0],purity_vs_clean=counts[3]/counts[1],resolved_archive_pairs_by_0_1_2_matches=hist,
        reproducible=bool(min(counts[3]/counts[0],counts[3]/counts[1])>=.8))
    log('reference',**json.loads(json.dumps(report,default=lambda a:a.tolist())))
    save(RES/'detection.json',report)
    save(RES/'splits.json',sets)
    # Expose a deterministic development window with multiple pairs, for review only.
    for x,y in sets['dev']:
        p=t[t.x.between(x+12,x+N-13)&t.y.between(y+12,y+N-13)]
        xy=p[['x','y']].values-[x,y]
        r,d=w.all_pix2world(x+N/2,y+N/2,0)
        plane=project(p.ra.values,p.dec.values,r,d)
        rows=pairs(im[y:y+N,x:x+N],mask[y:y+N,x:x+N],xy,plane=plane)
        if len(rows)<4:continue
        for row in rows:
            for k,key in enumerate(['i','j'],1):
                u=p.iloc[row[key]]
                row.update({f'id{k}':int(u.id),f'fits_x{k}':u.x,f'fits_y{k}':u.y,f'ra{k}':u.ra,f'dec{k}':u.dec})
        pd.DataFrame(rows).to_parquet(OUT/'observed_pairs.parquet')
        save(RES/'dev.json',dict(kind='OBSERVED',tile=C['tile'],x=x,y=y,xy=xy,paths=search(rows),pairs=rows))
        return
    raise ValueError('no development example')
if __name__=='__main__':reference()
