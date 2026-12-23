"""Draw every selected Galaxy Zoo comparison in matched order from tile 066."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
import pandas as pd
import numpy as np
from scipy.ndimage import gaussian_filter
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent))
from src.archive import tile
from src.ingest import robust

def draw():
    t=pd.read_csv(base.parent/'results/regions066.csv')
    v=t[t.id.notnull()].sort_values(['arm','field'])
    im=fits.getdata(tile,memmap=True)
    fig,axes=plt.subplots(2,6,figsize=(7.1,2.72))
    for ax,r in zip(axes.flat,v.itertuples(),strict=True):
        a=im[r.y:r.y+512,r.x:r.x+512].astype('f4')
        z=gaussian_filter((a-np.nanmedian(a))/robust(a[::4,::4]),.9)
        view=np.clip(35+54*np.arcsinh(z[166:346,166:346]*1.7),0,255).astype('uint8')
        ax.imshow(view,cmap='gray',vmin=0,vmax=255,interpolation='none',origin='lower')
        ax.set(xticks=[],yticks=[])
        ax.spines[:].set_visible(False)
        if r.arm=='merger_vote':
            ax.set_title(str(int(r.field)+1),fontsize=8,pad=3)
        if r.field==0:
            ax.set_ylabel('Merger vote' if r.arm=='merger_vote' else 'Smooth',fontsize=8)
        ax.set_xlabel('f = %.2f'%r.share,fontsize=7.5,color='#923516' if r.warning else '#193855',labelpad=3)
    fig.subplots_adjust(left=.039,right=.998,bottom=.082,top=.925,wspace=.045,hspace=.23)
    fig.savefig(base/'figures/morphology.pdf',metadata={'CreationDate':None})


if __name__=='__main__':
    draw()
