"""Rebuild the manuscript figures from the saved trial rows and ACS window."""
from pathlib import Path
import json,sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.base import OUT,RES
from src.archive import tile
from src.development import local
from src.ingest import robust
dest=Path(__file__).parent/'figures'
dest.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42})
ink='#182f47'
teal='#007b79'
red='#b24d18'
def recovery():
    data=json.loads((RES/'metrics.json').read_text())
    fig,axs=plt.subplots(1,3,figsize=(7.08,2.35),sharey=True)
    for i,(ax,k) in enumerate(zip(axs,[100,300,900])):
        t=[cell for cell in data['cells'] if cell['level']==k]
        for j,(a,color) in enumerate([('A',red),('B',teal)]):
            vals=np.array([p[a+'_rate'] for p in t])*100
            bounds=np.array([p[a+'_ci'] for p in t])*100
            ax.errorbar(np.arange(5)+(j-.5)*.14,vals,yerr=np.abs(bounds.T-vals),fmt=['s--','o-'][j],
                        c=color,label=['A   Geometry','B   Similarity'][j],ms=3.7,lw=1.2,elinewidth=.8,capsize=2)
        ax.set_title(f"{['Faint','Intermediate','Bright'][i]}   /   {k} σ",color=ink,fontsize=9.8,fontweight='bold')
        ax.set_xticks(np.arange(5),[str(p['split']) for p in t],fontsize=8)
        ax.set_xlim(-.37,4.37)
        ax.grid(axis='y',alpha=.22)
        ax.set_ylim(-6,106)
        ax.set_yticks([0,25,50,75,100])
    axs[0].set_ylabel('Paths recovered (%)')
    axs[0].legend(loc='upper left',fontsize=8,frameon=False)
    fig.supxlabel('Simulated splitting (arcsec)',y=.02,fontsize=9)
    fig.subplots_adjust(left=.095,bottom=.24,right=.99,top=.85,wspace=.14)
    fig.savefig(dest/'recovery.pdf')
    plt.close(fig)
def example():
    df=pd.read_csv(RES/'filter_study.csv')
    rec=df[(df.stage=='check')&(df.method=='Peaks')].nlargest(1,'detections').iloc[0]
    x,y=int(rec.x),int(rec.y)
    f=dest/'window.fits'
    if tile.exists():
        from astropy.wcs import WCS
        a,h=fits.getdata(tile,memmap=True,header=True)
        s=np.s_[y:y+512,x:x+512]
        h=WCS(h,naxis=2).slice(s).to_header()
        h['DATATYPE']='OBSERVED'
        fits.writeto(f,a[s],h,overwrite=True)
    a=fits.getdata(f)
    ref=local(pd.read_parquet(OUT/'reference.parquet'),x,y)
    xy=pd.read_parquet(OUT/'filter_sources.parquet')
    p=xy[(xy.field==rec.field)&xy.kept]
    fig,axs=plt.subplots(1,3,figsize=(7.08,2.65))
    for ax,method,color in zip(axs,['Reference','Peaks','Photutils'],['#91e8ff','#ffad6a','#6ef1cc']):
        vals=ref if method=='Reference' else p.loc[p.method==method,['fits_x','fits_y']].values-[x,y]
        b=np.arcsinh((a-np.nanmedian(a))/robust(a))
        ax.imshow(b,origin='lower',cmap='gray',vmin=-1.3,vmax=5.5)
        ax.scatter(*vals.T,facecolors='none',edgecolors=color,s=21,lw=.7)
        ax.plot([24,24+2/.03],[32,32],lw=1.7,c='white')
        ax.text(24,47,'2″',color='white',fontsize=8)
        ax.set(xlim=(0,511),ylim=(0,511))
        ax.set_title(('Filtered ' if method=='Photutils' else '')+method+f'   /   {len(vals)}',fontsize=9,color=ink,fontweight='bold')
        ax.axis('off')
        print(method,len(vals),x,y)
    fig.subplots_adjust(left=.001,right=.999,bottom=.001,top=.898,wspace=.024)
    fig.savefig(dest/'field.pdf')
    plt.close(fig)

def validation():
    dev=json.loads((RES/'paired_dev.json').read_text())['filtered_minus_peaks']['both']
    check=json.loads((RES/'validation_069.json').read_text())['paired']
    rows=[(dev['change'],dev['interval'])]
    for key in ('windows','spatial_blocks'):
        row=check[key]['both_fraction']
        rows.append((row['delta'],row['ci95']))
    fig,ax=plt.subplots(figsize=(7.08,1.98))
    ax.axvline(0,ls='--',lw=1,color=ink)
    for y,(delta,interval),color in zip([2,1,0],rows,[ink,teal,teal]):
        x=100*delta
        errors=np.abs(np.array(interval)*100-x).reshape(2,1)
        ax.errorbar(x,y,xerr=errors,fmt='o',color=color,capsize=4,lw=1.7,ms=5)
        ax.text(100*interval[1]+1,y,f'{x:+.1f}',va='center',color=color,fontweight='bold')
    ax.set_yticks([2,1,0],['066   Development','069   Windows','069   Spatial blocks'])
    ax.set(xlim=(-10,41),ylim=(-.54,2.54),xlabel='Filtered Photutils minus local peaks (percentage points)')
    ax.grid(axis='x',alpha=.2)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=8)
    fig.subplots_adjust(left=.213,right=.98,bottom=.29,top=.98)
    fig.savefig(dest/'validation.pdf')
    plt.close(fig)

if __name__=='__main__':
    recovery()
    example()
    validation()
