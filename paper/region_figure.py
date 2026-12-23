"""Render the head-to-head development counts directly from the audit ledger."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

base=Path(__file__).resolve().parent
t=pd.read_csv(base.parent/'results/regions066.csv')
keys=['SHORT','SIMULATED_PATH','OBSERVED','SIMULATED_TRAIL']
v=t.groupby('arm')[['counted','span_retained','retained']].sum().loc[keys]
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(7.1,2.56))
for j,(col,label,color) in enumerate(zip(v,['Score only','Minimum span','Connected light'],['#314866','#BC601B','#007769'])):
    b=ax.barh(np.arange(4)+(j-1)*.24,v[col],height=.205,color=color,label=label)
    ax.bar_label(b,padding=3,fontsize=8,color=color)
ax.set_yticks(range(4),['Short paths','Six-source paths','Original sky','Added streaks'])
ax.invert_yaxis()
ax.set_xlim(0,99)
ax.set_xticks(range(0,91,15))
ax.set_axisbelow(True)
ax.grid(axis='x',color='#dfE5E9',lw=.7)
ax.tick_params(length=0)
ax.spines[:].set_visible(False)
ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.45,.98),ncol=3)
fig.tight_layout(pad=.3)
fig.savefig(base/'figures/regions.pdf',metadata={'CreationDate':None})
