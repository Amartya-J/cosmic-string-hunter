"""Build the two external-validation manuscript pages from the released rows."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.finite_source066 import RES, ROOT
from src.galsim_summary import summary

TEAL='#00746e'
INK='#182d3a'
LIGHT='#b7d9d6'
RUST='#a54b2a'


def page(title, intro):
    f=plt.figure(figsize=(8.5,11))
    label(f,.95,'EXTERNAL VALIDATION   /   HUBBLE ACS F814W   /   COSMOS',9,True,TEAL)
    label(f,.906,title,21,True)
    label(f,.85,intro,10.3)
    return f


def label(f,y,s,size=10,bold=False,color=INK):
    f.text(.09,y,s,va='top',fontsize=size,weight='bold' if bold else 'normal',color=color)


def axes(f,bounds):
    a=f.add_axes(bounds)
    a.spines[['top','right']].set_visible(False)
    a.tick_params(labelsize=8)
    a.set_axisbelow(True)
    a.grid(axis='y',alpha=.17)
    return a


def build():
    s=summary()
    d=pd.read_csv(RES/'external_subtraction.csv')
    g=pd.read_csv(RES/'external_guard.csv')
    t=d.merge(pd.read_csv(RES/'external_response.csv'),on='id')
    with PdfPages(ROOT/'paper/figures/external_transfer_appendix.pdf',
                  metadata={'CreationDate':None}) as pdf:
        f=page('A cleaner galaxy can hide a double',
               'We froze the subtraction algorithm and applied it to new galaxy stamps from the GalSim\n'
               'COSMOS example. We then added a known double image and measured what survived.')
        a=axes(f,[.13,.53,.31,.22])
        for j,(name,v) in enumerate([('Original',d.rms_gain_percent),('Buffered',g.gain_percent)]):
            a.scatter(j+np.linspace(-.12,.12,len(v)),v.sort_values(),s=12,color=TEAL,alpha=.70)
            a.plot([j-.22,j+.22],[v.median()]*2,color=INK,lw=2)
        a.axhline(0,color='0.5',lw=.8);a.set(xlim=(-.5,1.5),xticks=[0,1],xticklabels=['Original','Buffered'],
            ylabel='Held-out RMS improvement (%)',title='Foreground fit')
        a=axes(f,[.62,.53,.27,.22])
        for r in t.itertuples():
            a.plot([0,1],[100*r.center_mixture,100*r.outside_mixture],color=LIGHT,lw=1)
        med=t[['center_mixture','outside_mixture']].median()*100
        a.plot([0,1],med,color=TEAL,marker='o',ms=5,lw=2)
        a.axhline(0,color='0.5',lw=.8);a.set(xlim=(-.25,1.25),xticks=[0,1],xticklabels=['Centered','Offset'],
            ylabel='Retained template amplitude (%)',title='Same double, two positions')
        label(f,.458,'Left: each point is one galaxy. Bars mark medians. The buffered comparison uses a common\n'
              'optimizer for one and four components. Right: each line connects the same injected pair on one\n'
              'galaxy. Negative amplitudes mean the residual change projects against the template.',9)
        label(f,.365,'The fit transferred, with a smaller gain across wider gaps',12,True,TEAL)
        label(f,.329,'Four components reduced held-out RMS on 27/27 galaxies (median 68.0%). With larger\n'
              'held-out regions and a two-pixel training guard, 22/27 improved (median 29.4%). Only\n'
              '2/27 passed the original peak-residual cutoff on both checkerboard halves.',10)
        label(f,.235,'The pair’s location changed how much signal survived',12,True,TEAL)
        label(f,.199,'Across 21 eligible galaxies, median retained amplitude was 12.5% for centrally placed\n'
              'pairs and 87.1% at two model scale radii. Every galaxy retained more off center. The\n'
              'median within-galaxy difference was 68.1 percentage points. For a single ellipse, the\n'
              'median retained amplitudes were 69.3% and 95.0%, respectively.',10)
        label(f,.060,'Independent objects in one survey. Noiseless injected templates; a detection rate requires a search.',8.5)
        pdf.savefig(f);plt.close(f)
        f=page('Predicting what subtraction removes',
               'Can the fit to the original galaxy predict what happens to a hypothetical double? We used its\n'
               'local linear response, then checked each prediction against a full nonlinear refit after injection.')
        for j,arm in enumerate(['center','outside']):
            a=axes(f,[.13+.46*j,.52,.30,.23])
            pred=t['pred_'+arm]*100;obs=t[arm+'_mixture']*100
            lo=min(pred.min(),obs.min())-4;hi=max(pred.max(),obs.max())+4
            a.plot([lo,hi],[lo,hi],ls='--',color='0.55',lw=1)
            a.scatter(pred,obs,s=20,color=TEAL,alpha=.82)
            if j==0:
                r=t.loc[t.center_mixture.idxmin()]
                a.annotate(str(int(r.id)),(100*r.pred_center,100*r.center_mixture),xytext=(4,5),
                           textcoords='offset points',fontsize=8,color=RUST)
            a.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Predicted amplitude (%)',
                  ylabel='Measured amplitude (%)',title=['Centered pairs','Offset pairs'][j])
        label(f,.441,'Dashed lines indicate exact predictions. The panels use different axis ranges to display all 21\n'
              'galaxies. Both axes use the injected amplitude as their unit.',9)
        label(f,.364,'Offset responses were more predictable',12,True,TEAL)
        label(f,.328,'Mean absolute forecast error was 1.9 percentage points off center and 22.3 points at\n'
              'the center. Using the median of other sky cells gave 11.2 and 26.3 points, respectively.\n'
              'For galaxy 114235 the centered forecast was +13.2%; the measured response was\n'
              '−230.2%. The linear approximation missed this failure.',10)
        label(f,.217,'Scope and prior work',12,True,TEAL)
        label(f,.181,'Of 100 stamps, 27 were excluded by sky position and 46 lacked sufficient blocks. Six\n'
              'more lacked injection clearance. All doubles used a 0.30-arcsec separation and one\n'
              'brightness. Lens-light oversubtraction is documented by Brault & Gavazzi (2015);\n'
              'He et al. (2024) used multi-Gaussian lens light, and Pueyo (2016) studied linear\n'
              'throughput prediction in high-contrast imaging. The paired measurements here apply\n'
              'to this foreground fitter, sample and compact-double geometry.',9.6)
        label(f,.048,'29 DEC 2026   /   COSMIC STRING HUNTER',8,True,TEAL)
        pdf.savefig(f);plt.close(f)


if __name__=='__main__':
    build()
