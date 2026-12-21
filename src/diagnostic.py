"""Calibration-only crowding and false-alarm audit. No cut or threshold changes."""
from .calibration import *
def main():
    im=fits.getdata(tile,memmap=True)
    mask=fits.getdata(OUT/'mask.fits',memmap=True)
    clean=pd.read_parquet(OUT/'clean.parquet')
    ref=pd.read_parquet(OUT/'reference.parquet')
    parts=[]
    for label in ['mock','untouched']:
        tab=pd.read_parquet(OUT/f'{label}.parquet')
        most=tab.nlargest(1,'npairs').iloc[0]
        x,y=int(most.x),int(most.y)
        a=im[y:y+N,x:x+N].astype(float)
        m=mask[y:y+N,x:x+N]
        xy=detect(a,m)
        def within(t):return t[t.x.between(x+12,x+N-13)&t.y.between(y+12,y+N-13)]
        bg=np.nanmedian(a)
        sig=robust(a)
        v=np.clip(36+32*np.arcsinh((a-bg)/sig),0,255)
        pic=Image.fromarray(v.astype('uint8')).convert('RGB')
        draw=ImageDraw.Draw(pic)
        for u,v in xy:draw.ellipse([u-4,v-4,u+4,v+4],outline='#ffb52d')
        for u,v in within(clean)[['x','y']].values-[x,y]:draw.ellipse([u-9,v-9,u+9,v+9],outline='#32e2ed',width=2)
        pic.save(OUT/f'crowding-{label}.png')
        parts.append(dict(group=label,x=x,y=y,local_peaks_on_original=len(xy),archive_objects=len(within(ref)),
            clean_objects=len(within(clean)),repeat_count=len(tab[(tab.x==x)&(tab.y==y)]),
            median_pairs=tab.npairs.median(),mean_pairs=tab.npairs.mean(),maximum_pairs=int(most.npairs)))
    save(RES/'crowding.json',parts)
if __name__=='__main__':main()
