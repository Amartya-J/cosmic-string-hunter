"""Render the comparison of galaxy-light models for field 281."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import AsinhNorm, SymLogNorm
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.finite_source066 import ROOT, read_sizes
from src.galaxy_light066 import evaluate, load_window


def build(table, panels):
    fig = plt.figure(figsize=(8.5,11))
    ink, teal = '#152737','#006b70'
    def label(y, text, size=10, bold=False, x=.09, color=ink):
        fig.text(x,y,text,va='top',color=color,fontsize=size,
                 weight='bold' if bold else 'normal')
    label(.945,'APPENDIX    /    COSMOS ACS F814W    /    FIELD 281',9,True,color=teal)
    label(.907,'Subtracting the bright galaxy',21,True)
    label(.854,'Galaxy 12353 has a compact center and extended light. We fitted four positive\n'
          'elliptical Gaussians with different widths, shapes and centers, plus a local sky plane.')
    for j,(key,title) in enumerate([('observed','Observed light'),('ellipse','One ellipse: residual'),
                                     ('mixture','Four components: residual')]):
        ax=fig.add_axes([.09+.283*j,.596,.246,.19])
        arr=panels[key]
        # Center on the same observed maximum in every panel.
        iy,ix=np.unravel_index(np.argmax(panels['observed']),arr.shape)
        cut=arr[iy-32:iy+33,ix-32:ix+33]
        if key=='observed':
            ax.imshow(cut,origin='lower',cmap='gray',norm=AsinhNorm(.025,vmin=0,vmax=3.7))
        else:
            ax.imshow(cut,origin='lower',cmap='RdBu_r',norm=SymLogNorm(.03,vmin=-.5,vmax=.5))
        ax.set_axis_off()
        ax.set_title(title,loc='left',fontsize=10,weight='bold',color=ink)
    label(.583,'Each panel spans 1.95 arcsec. Residual panels share a scale. Red marks excess light after\n'
          'subtraction and blue marks oversubtraction. Panels show all pixels from the first fit.',9)
    label(.512,'How much error remains on held-out pixels?',13,True,color=teal)
    label(.474,'Alternating 4 × 4 pixel blocks supplied the training data. We measured the other\n'
          'blocks, swapped the two halves and repeated the fit. Both halves share one galaxy.')
    cols=[.09,.31,.50,.70]
    for x,t in zip(cols,['Galaxy 12353','One ellipse','Four components','RMS reduction']):
        label(.400,t,9,True,x=x)
    for j,(fold,name) in enumerate([(1,'Original split'),(0,'Swapped split')]):
        records=table[(table.id==12353)&(table.held_parity==fold)].set_index('model')
        a,b=records.loc['ellipse'],records.loc['mixture_4']
        for x,t in zip(cols,[name,f'{a.peak_mad:.1f}',f'{b.peak_mad:.1f}',
                              f'{100*(1-b.core_rms/a.core_rms):.1f}%']):
            label(.366-.032*j,t,x=x)
    label(.270,'The middle columns show peak residuals in units of local background scatter. Both\n'
          'four-component fits exceed the existing cutoff of 5. RMS reduction uses the actual\n'
          'image units of the held-out block means, independent of that normalization.')
    label(.169,'Limits of the fit',11,True,color=teal)
    label(.140,'All three galaxies came from one development cutout. The assumed Gaussian blur has\n'
          'a width of 1.25 pixels. A local stellar point-spread function and independent exposure\n'
          'data are needed to disentangle remaining model errors from image noise.',9.5)
    label(.048,'29 DEC 2026    /    GALAXY-LIGHT MODEL',8,True,color=teal)
    fig.savefig(ROOT/'paper/figures/galaxy_light_appendix.pdf',metadata={'CreationDate':None})
    plt.close(fig)


if __name__=='__main__':
    table,_,panels=evaluate(load_window(),read_sizes())
    build(table,panels)
