"""Replay galaxy-count, geography, and forecast summaries from the saved rows."""
import json
import numpy as np
import pandas as pd
from .finite_source066 import RES


def metrics(d):
    return dict(n=len(d),improved=int((d.rms_gain_percent>0).sum()),gain=float(d.rms_gain_percent.median()),
                pairs=int(d.center_mixture.count()),paired_gain=float(d.offset_gain_mixture.median()),
                center=float(d.center_mixture.median()),outside=float(d.outside_mixture.median()))


def forecast_errors(d):
    result={}
    for arm in ('center','outside'):
        p=d['pred_'+arm]
        t=d[arm+'_mixture']
        for label,pred in [('tangent',p),('unity',np.ones(len(d))),('other_cells',d[arm+'_baseline'])]:
            errors=abs(t-pred)
            result[f'{arm}_{label}_mean_abs_error']=float(errors.mean())
            result[f'{arm}_{label}_median_abs_error']=float(errors.median())
        result[arm+'_rank_corr']=float(p.rank().corr(t.rank()))
    return result


def summary():
    a=pd.read_csv(RES/'external_subtraction.csv')
    pred=pd.read_csv(RES/'external_response.csv')
    d=a.merge(pred,on='id',validate='one_to_one')
    for arm in ('center','outside'):
        d[arm+'_baseline']=[d.loc[(d.cell_x!=r.cell_x)|(d.cell_y!=r.cell_y),arm+'_mixture'].median()
                             for r in d.itertuples()]
    cells=list(a.groupby(['cell_x','cell_y']).groups)
    measures=[]
    forecasts=[]
    for x,y in cells:
        measures.append(metrics(a[(a.cell_x!=x)|(a.cell_y!=y)]))
        subset=d[(d.cell_x!=x)|(d.cell_y!=y)].copy()
        # Exclude the omitted cell from each comparison baseline as well.
        for arm in ('center','outside'):
            subset[arm+'_baseline']=[subset.loc[(subset.cell_x!=r.cell_x)|(subset.cell_y!=r.cell_y),
                                                arm+'_mixture'].median() for r in subset.itertuples()]
        forecasts.append(forecast_errors(subset))
    def ranges(rows):
        return {k:[min(r[k] for r in rows),max(r[k] for r in rows)] for k in rows[0]}
    g=pd.read_csv(RES/'external_guard.csv')
    return dict(primary=metrics(a),cells=len(cells),injection_cells=len(d.groupby(['cell_x','cell_y'])),
                passes={m:int(a['passes_'+m].sum()) for m in ['ellipse','mixture']},
                ellipse_throughput={arm:float(d[arm+'_ellipse'].median()) for arm in ('center','outside')},
                positive_offsets=int((d.offset_gain_mixture>0).sum()),
                guard=dict(n=int(g.gain_percent.count()),improved=int((g.gain_percent>0).sum()),
                           median_gain=float(g.gain_percent.median())),
                geography={str(k):metrics(s) for k,s in a.groupby((a.cell_x+a.cell_y)%2)},
                geographic_forecast={str(k):forecast_errors(s) for k,s in d.groupby((d.cell_x+d.cell_y)%2)},
                leave_cell_out=ranges(measures),forecast=forecast_errors(d),
                forecast_leave_cell_out=ranges(forecasts))


if __name__=='__main__':
    (RES/'external_summary.json').write_text(json.dumps(summary(),indent=2,allow_nan=False)+'\n')
