"""Offline summaries of paired ablations and spatial variation on unseen sky."""
import json
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from .base import RES,digest,save
from .components import NAMES
from .transfer089 import CONTROL,INPUTS,TRIALS,audit
from .review_statistics import paired

FIT=RES/'component_fit.csv'


def ablations(t):
    observed=t[t.kind=='OBSERVED'].set_index('field')
    simulated=t[t.kind=='SIMULATED'].set_index('field')
    if (len(t)!=180 or not observed[['x','y']].equals(simulated[['x','y']])
        or not simulated.groupby(['split','level']).size().eq(6).all()):
        raise ValueError('fit sample')
    rows={}
    for k in NAMES:
        ref=simulated['hitfull']
        a=simulated['hit'+k]
        counts=paired(a,ref)
        n=counts['A_only']+counts['B_only']
        rows[k]=dict(localized=int(a.sum()),full_only=counts['B_only'],variant_only=counts['A_only'],
                     full_minus_variant=counts['B_minus_A'],conservative95=counts['ci95'],
                     mcnemar=float(binomtest(counts['B_only'],n).pvalue) if n else 1.,
                     null_median=float(observed[k].median()),null_max=float(observed[k].max()))
    return rows


def block_sensitivity(obs,record):
    x=(obs.x-96)//(4*576)
    y=(obs.y-96)//(4*576)
    cols=['geometry','full']
    flags=pd.DataFrame({k:(obs[k]>record[k]['strict_cutoff']).astype(int) for k in cols})
    counts=flags.assign(total=1).groupby([x,y]).sum()
    gen=np.random.default_rng(890224)
    a=counts.to_numpy()
    draws=a[gen.integers(0,len(a),size=(10000,len(a)))].sum(1)
    delta=(draws[:,1]-draws[:,0])/draws[:,2]
    return dict(n_blocks=len(a),block_width_pixels=2304,draws=10000,seed=890224,
                range95=np.quantile(delta,[.025,.975]),max_alerts_per_block=counts[cols].max().to_dict(),
                occupied_blocks=(counts[cols]>0).sum().to_dict())


def summarize():
    files=[FIT,INPUTS,CONTROL]
    read=lambda p:pd.read_csv(p,float_precision='round_trip')
    t=read(INPUTS)
    record=audit(t)
    if json.loads(CONTROL.read_text())!=json.loads(json.dumps(record,default=lambda a:a.tolist())):
        raise ValueError('control mismatch')
    obs=t[t.role=='audit']
    report=dict(fit=ablations(read(FIT)),block_sensitivity=block_sensitivity(obs,record),
                observed_area_arcmin2=obs.usable.sum()*.03**2/3600,
                role_medians=t.groupby('role')[['pixel_sigma','sources','npairs']].median().to_dict())
    if record['agreement']['passed']:
        files.append(TRIALS)
        g=read(TRIALS)
        report['injection']=dict(n=len(g),resolved2=int(sum(g.resolved>=2)),
              recovery_difference=paired(g.recovergeometry,g.recoverfull),
              counts={k:int(g[k].sum()) for k in g if k.startswith(('hit','alarm','recover'))},
              by_cell=g.groupby(['level','split']).agg(n=('field','size'),
                geometry=('recovergeometry','sum'),full=('recoverfull','sum'),
                geom_hit=('hitgeometry','sum'),full_hit=('hitfull','sum')).reset_index().to_dict('records'))
    return dict(inputs={p.name:digest(p) for p in files},
                scope='Development localization and independent one-strip diagnostics. '
                      'Marginal intervals only. No attribution of discovery significance.',**report)


if __name__=='__main__':
    save(RES/'component_report.json',summarize())
