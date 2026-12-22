"""Draw the development selection tradeoff from saved counts."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd
from .base import RES


def draw():
    plt.rcParams.update({'svg.hashsalt':'066','font.family':'DejaVu Sans','font.size':10})
    fig,ax = plt.subplots(figsize=(8.6,4.6))
    ink,green,red = '#172e46','#006e69','#ae491b'
    fig.subplots_adjust(left=.11, right=.965, bottom=.16, top=.78)
    fig.text(.055,.918,'How much does stricter selection cost?',weight='bold',color=ink,size=16)
    fig.text(.055,.846,'ACS 066    /    100 development windows    /    Each point is a tested brightness rule.',color=ink)
    ax.fill_between([.80,.85],.90,1.04,color='#ddf3ef')
    ax.axhline(.90,color=ink,ls='--',lw=.9)
    ax.axvline(.80,color=ink,ls='--',lw=.9)
    for name,c,marker,label in [('strict',red,'s','Initial rules'),('grid',green,'o','Extended rules')]:
        d = pd.read_csv(RES/f'selection_{name}.csv')
        ax.scatter(d.recall,d.retention,c=c,marker=marker,s=27,alpha=.72,label=label)
    rule=json.loads((RES/'selection_lock.json').read_text())['rule']
    hit=d[(d.radius==rule['radius']) & (d.snr==rule['snr']) & (d.fraction_cut==rule['fraction'])].iloc[0]
    ax.scatter(hit.recall,hit.retention,facecolors='none',edgecolors=ink,s=140,lw=1.6,label='Chosen rule')
    ax.set(xlim=(.63,.85),ylim=(.28,1.04),xlabel='Fraction of 544 selected galaxies matched',
           ylabel='Fraction of 38 baseline pairs retained')
    ax.set_xticks([.65,.70,.75,.80,.85])
    ax.xaxis.set_major_formatter(PercentFormatter(1,0))
    ax.yaxis.set_major_formatter(PercentFormatter(1,0))
    ax.legend(loc='lower right',frameon=False,fontsize=9)
    ax.grid(True,alpha=.13)
    ax.spines[['top','right']].set_visible(False)
    path = RES/'selection_fit.svg'
    fig.savefig(path,metadata={'Date':None})
    path.write_text(''.join(line.rstrip()+'\n' for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == '__main__':
    draw()
