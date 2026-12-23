"""Create the length comparison and first two aligned trial illustrations."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from astropy.io import fits
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from src.linked066 import tile,render,ROWS,FIELDS,S
from src.review_wide import dev_models
from src.ingest import robust
from src.length066 import OUTPUT

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
navy='#173856'
teal='#007b70'
orange='#ac5416'


def density():
    t=pd.read_csv(OUTPUT).groupby(['model','length'])[['n','two_plus']].sum()
    fig,axes=plt.subplots(1,2,figsize=(7.1,2.58))
    for ax,models,names,colors,lim,title in [
        (axes[0],['fixed','ceiling'],['0.8 arcsec','0.5184 arcsec'],[navy,teal],80,'All selected centers'),
        (axes[1],['lp','ez'],['LePhare','EAZY'],[navy,orange],8,'Distance-dependent widths')]:
        for j,(key,name,color) in enumerate(zip(models,names,colors)):
            g=t.loc[key]
            ax.plot(g.index,100*g.two_plus/g.n,color=color,lw=1.6,label=name,marker=['o','s'][j],ms=4,
                    ls=['-','--'][j])
        ax.set_ylim(0,lim)
        ax.set_xlim(5,125)
        ax.set_xticks([10.08,32.64,60,120],['10.08','32.64','60','120'])
        ax.set_xlabel('Length (arcsec)')
        ax.set_title(title,fontsize=10,fontweight='bold',color=navy)
        ax.legend(frameon=False,fontsize=8,loc='upper left')
        ax.grid(axis='y',color='#d3dce3',lw=.6)
        ax.spines[['top','right']].set_visible(False)
        ax.set_ylabel('At least two centers (%)',fontsize=8)
    fig.tight_layout(pad=.4)
    fig.savefig(base/'figures/length.pdf',metadata={'CreationDate':None})


def examples():
    im=fits.getdata(tile,memmap=True)
    models=dev_models(im)
    rows=pd.read_csv(ROWS).query("arm=='ALIGNED'").sort_values('field')
    fig,axes=plt.subplots(2,1,figsize=(7.1,3.38))
    for ax,r in zip(axes,rows.itertuples()):
        a,g=render(im[r.y:r.y+1536,r.x:r.x+512],models,r,'ALIGNED')
        z=gaussian_filter((a-np.nanmedian(a))/robust(a[::4,::4]),1.)
        image=np.clip(24+51*np.arcsinh(z*1.45),0,255).astype('uint8')
        # Transpose without resampling. The central 320 columns are shown.
        ax.imshow(image[:,96:416].T,origin='lower',extent=(-.5,1535.5,95.5,415.5),
                  cmap='gray',vmin=0,vmax=255,interpolation='none')
        for j in [511.5,1023.5]:
            ax.axvline(j,color='white',lw=.6,ls=':')
        for angle,rho,c,ls in [(r.ends_theta,r.ends_rho,'#ffb065','-'),(g['theta'],g['rho'],'#65f9e0','--')]:
            theta=np.deg2rad(angle)
            y=np.array([0.,1535.])
            x=(rho/S-(y-768)*np.sin(theta))/np.cos(theta)+256
            ax.plot(y,x,color=c,lw=.85,linestyle=ls)
        for u in g['truth']:
            x,y=u['points'].mean(axis=0)
            ax.add_patch(plt.Circle((y,x),34,fill=False,ec='#65f9e0',lw=.9))
        ax.set(xlim=(0,1536),ylim=(96,416))
        ax.set_axis_off()
        ax.set_title('Triplet %d     |     Outer doubles selected  %d / 2     |     Largest endpoint error  %.2f arcsec'%
                     (r.field,r.ends_matches,r.ends_error),loc='left',pad=3,color=navy,fontsize=9)
    fig.subplots_adjust(left=.005,right=.995,top=.94,bottom=.005,hspace=.22)
    fig.savefig(base/'figures/linked.pdf',metadata={'CreationDate':None})


if __name__=='__main__':
    density()
    examples()
