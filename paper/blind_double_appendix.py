"""Illustrate the locked blind operating point and its exploratory follow-up."""
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.blind_double import ROOT,RES

INK='#172d39'
TEAL='#006c69'
GRAY='#647482'


def build():
    counts=pd.read_csv(RES/'blind_counts.csv').query("scene=='double'")
    oracle=pd.read_csv(RES/'blind_oracle.csv')
    fig=plt.figure(figsize=(8.5,11))
    def text(y,s,size=10,bold=False,color=INK):
        fig.text(.085,y,s,fontsize=size,color=color,va='top',weight='bold' if bold else 'normal')
    text(.95,'BLIND SEARCH   /   HUBBLE ACS F814W   /   COSMOS',9,True,TEAL)
    text(.908,'A stronger signal still missed the alarm cutoff',18,True)
    text(.852,'We searched 300 candidate midpoints and angles on each galaxy. One method correlates the\n'
         'foreground residual with a double. The other discounts patterns the galaxy model can mimic.')
    axes=[fig.add_axes([.14,.525,.31,.215]),fig.add_axes([.61,.525,.30,.215])]
    for method,color,label in [('ordinary',GRAY,'Ordinary'),('projected',TEAL,'Projected')]:
        o=oracle[oracle.method==method].groupby('strength').fraction.median()
        d=counts[counts.method==method]
        axes[0].plot(o.index,100*o,'o-',color=color,label=label)
        axes[1].plot(d.strength,d.located,'o-',color=color,label=label)
    for ax,title,ylabel,ylim in zip(axes,['Known position','Blind best match'],
                                   ['Median recovered amplitude (%)','Correct poses out of 21'],[(0,105),(0,21)]):
        ax.set(title=title,xlabel='Injected peak / sky RMS',ylabel=ylabel,xticks=[5,10,20],ylim=ylim)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.18)
        ax.tick_params(labelsize=8)
    axes[0].legend(frameon=False,fontsize=8,loc='center right')
    text(.452,'Left: after the blind search, we evaluated the incremental amplitude at the true continuous\n'
         'pose. Right: the highest-scoring grid pose had to lie within two pixels and 15° of truth.\n'
         'A confirmed recovery in this experiment also required crossing a separate alarm threshold.',9)
    text(.354,'Locked test on 21 previously unscored galaxies',12,True,TEAL)
    text(.317,'At the highest strength, projection localized 13/21 doubles versus 6/21 ordinarily. Neither\n'
         'method alerted on any test image, including all injected doubles and all untouched images.\n'
         'The cutoffs were set using the full search on 24 other galaxies with different stamp coverage.')
    text(.213,'Exploratory check with calibration from other sky cells',12,True,TEAL)
    text(.176,'At the highest strength, projection recovered 3/21 doubles, with 2/21 untouched galaxies\n'
         'flagged. Ordinary matching recovered 1/21, with 1/21 flagged. A single elongated source\n'
         'matched in flux and shape moments generated two projected alerts; neither matched its pose.\n'
         'These operating points need replication on new, comparably selected images.',9.8)
    text(.052,'30 DEC 2026    /    0.30-ARCSEC SIMULATED DOUBLE IMAGES',8,True,TEAL)
    fig.savefig(ROOT/'paper/figures/blind_double_appendix.pdf',metadata={'CreationDate':None})
    plt.close(fig)


if __name__=='__main__':
    build()
