"""Build the manuscript appendix from the measured development rows."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.finite_source066 import RES, ROOT, SCALE, render_stamp


def build():
    rows = pd.read_csv(RES/'finite_source066.csv')
    residuals = pd.read_csv(RES/'subtraction066.csv')
    line = pd.read_csv(RES/'pilot_lines066.csv').query('field == 118').iloc[0]
    case = rows.query("field == 118 and id == 6209 and model == 'lp'").iloc[0]
    source = pd.read_csv(RES/'length_sources066.csv').query('id == 6209').iloc[0]
    phase = np.array([source.x,source.y]) - np.rint([source.x,source.y])
    n = np.array([np.cos(line.normal_rad),np.sin(line.normal_rad)])
    images = [render_stamp(case.sigma_px, w, n, case.offset_px, phase) for w in (0.,case.width_px)]
    images = [a[len(a)//2-22:len(a)//2+23,len(a)//2-22:len(a)//2+23] for a in images]
    fig = plt.figure(figsize=(8.5,11),facecolor='white')
    ink, teal = '#152737', '#006b70'

    def label(y, words, size=10, weight='normal', color=ink, x=.09):
        fig.text(x,y,words,fontsize=size,weight=weight,color=color,va='top',family='DejaVu Sans')

    label(.945,'APPENDIX    /    COSMOS ACS F814W    /    TILE 066',9,'bold',teal)
    label(.907,'How much light crosses the line?',21,'bold')
    label(.859,'A galaxy can straddle a lensing strip even when its center falls outside it.\n'
          'We tested this effect on ten preselected 120-arcsecond development tracks.',10.5)
    labels = ['Unlensed model','Lensed model','Change in light']
    peak = images[0].max()
    for i,a in enumerate([images[0],images[1],images[1]-images[0]]):
        ax = fig.add_axes([.089+i*.283,.585,.246,.22])
        if i<2:
            ax.imshow(a/peak,origin='lower',vmin=0,vmax=1,cmap='magma')
        else:
            ax.imshow(a/peak,origin='lower',vmin=-.32,vmax=.32,cmap='RdBu_r')
        # Coordinates in the panel are relative to the nearest integer source center.
        v = np.arange(-30,31)
        u = phase[0]+(-case.offset_px-n[1]*(v-phase[1]))/n[0]
        ax.plot(u+22,v+22,color='white',lw=.85,ls='--',alpha=.88)
        ax.set(xlim=(-.5,44.5),ylim=(-.5,44.5))
        ax.set_axis_off()
        ax.set_title(labels[i],loc='left',fontsize=10.5,fontweight='bold',color=ink)
    label(.59,f'Field 118, catalog galaxy 6209. Each panel spans 1.35 arcsec. The dashed line marks the string.\n'
          f'The center misses the strip by {(abs(case.offset_px)-case.width_px/2)*SCALE:.3f} arcsec. The model adds '
          f'{100*case.extra_flux_fraction:.1f}% to the total flux.\nThe first two images share a scale. '
          'Red and blue mark gains and losses in the difference image.',9)
    wing = rows[(~rows.center_inside) & (rows.extra_flux_fraction>=.1)]
    lp = wing[wing.model=='lp']
    label(.508,'What the center count misses',13,'bold',teal)
    label(.479,f'With either redshift estimate, {len(lp)} off-center galaxies on {lp.field.nunique()} tracks gained at least 10%\n'
          f'in integrated light. Only {(lp.width_px*SCALE>=.2).sum()} of the eight met the search’s 0.2-arcsecond minimum split.\n'
          'Extra light alone does not establish that the detector resolves a second image.',10)
    label(.402,'Can the original galaxy be subtracted?',13,'bold',teal)
    label(.373,'On a separate crowded Hubble cutout, we fitted three catalog galaxies and checked\n'
          'the largest residual in held-out central blocks against the local background scatter.',10)
    tab = residuals.pivot(index='id',columns='model',values='peak_residual_mad')
    y = .317
    for x,w in zip([.09,.29,.51,.72],['Galaxy ID','Circular model','Fitted ellipse','Ellipse check']):
        label(y,w,9,'bold',x=x)
    for j,(src,r) in enumerate(tab.iterrows()):
        for x,w in zip([.09,.29,.51,.72],[str(src),f'{r.catalog_circle:.1f}',f'{r.fitted_ellipse:.1f}',
                                             'Pass' if r.fitted_ellipse<=5 else 'Fail']):
            label(y-.026*(j+1),w,10,x=x)
    label(.207,'A value above five triggers review. Galaxy 12353 leaves a bright residual even with\n'
          'a fitted ellipse. This blocks its use for a replacement injection with this model.',10)
    label(.143,'Model scope',10,'bold',teal)
    label(.121,'Gaussian profiles use catalog half-light radii and an assumed 1.25-pixel Gaussian PSF.\n'
          'The source models are noiseless. The ten enriched tracks cannot estimate sky frequency.\n'
          'Full-track image reconstruction and detector calibration remain open.',9)
    label(.044,'29 DEC 2026    /    DEVELOPMENT STUDY',8,'bold',teal)
    fig.savefig(ROOT/'paper/figures/finite_source_appendix.pdf',metadata={'CreationDate':None})
    plt.close(fig)


if __name__=='__main__':
    build()
