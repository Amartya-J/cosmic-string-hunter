"""Grade fixed and leave-one-cell-out operating points without tuning on injections."""
import json
import numpy as np
import pandas as pd
from .blind_double import RES, METHODS, threshold


def cell_check(blind,control,inventory):
    sky=inventory[['id','cell_x','cell_y']]
    original=blind[blind.strength==0].merge(sky,on='id',validate='many_to_one')
    scenes=pd.concat([blind.assign(scene=np.where(blind.strength==0,'untouched','double')),
                      control.assign(scene='single')],ignore_index=True).merge(sky,on='id',validate='many_to_one')
    cuts=[]
    for (method,x,y),_ in scenes.groupby(['method','cell_x','cell_y']):
        other=original[(original.method==method)&((original.cell_x!=x)|(original.cell_y!=y))]
        cuts.append(dict(method=method,cell_x=x,cell_y=y,n_other=len(other),cell_cut=threshold(other.score)))
    scenes=scenes.merge(pd.DataFrame(cuts),on=['method','cell_x','cell_y'],validate='many_to_one')
    scenes['cell_alert']=scenes.score>np.maximum(0,scenes.cell_cut)
    scenes['cell_matched']=scenes.cell_alert & scenes.localized.fillna(0).astype(bool)
    return scenes


def paired(group,a,b):
    va=group[a].astype(bool)
    vb=group[b].astype(bool)
    return dict(both=int((va&vb).sum()),first_only=int((va&~vb).sum()),second_only=int((~va&vb).sum()),
                neither=int((~va&~vb).sum()))


def run():
    inv=pd.read_csv(RES/'blind_inventory.csv')
    d=pd.read_csv(RES/'blind_outcomes.csv')
    c=pd.read_csv(RES/'blind_elongated_outcomes.csv')
    oracle=pd.read_csv(RES/'blind_oracle.csv')
    table=cell_check(d,c,inv)
    table.to_csv(RES/'blind_cell_check.csv',index=False,float_format='%.12g')
    counts=table.groupby(['scene','strength','method']).agg(n=('id','size'),alerts=('alert','sum'),
        located=('localized','sum'),matched=('recovered','sum'),cell_alerts=('cell_alert','sum'),
        cell_matched=('cell_matched','sum')).astype(int).reset_index()
    counts.to_csv(RES/'blind_counts.csv',index=False)
    comparisons=[]
    for (scene,strength),g in table.groupby(['scene','strength']):
        for target in ('alert','localized','recovered','cell_alert','cell_matched'):
            if strength==0 and target in ('localized','recovered','cell_matched'):
                continue
            p=g.pivot(index='id',columns='method',values=target)
            comparisons.append(dict(contrast='ordinary vs projected',scene=scene,strength=int(strength),
                measure=target,**paired(p,'ordinary','projected')))
    for (method,strength),g in table[table.strength>0].groupby(['method','strength']):
        for target in ('recovered','cell_matched'):
            p=g.pivot(index='id',columns='scene',values=target)
            comparisons.append(dict(contrast='double vs single',scene=method,strength=int(strength),
                measure=target,**paired(p,'double','single')))
    medians=oracle.groupby(['strength','method']).fraction.median().reset_index()
    bg=table[table.strength==0]
    cal=pd.read_csv(RES/'blind_calibration.csv')
    cuts=json.loads((RES/'blind_thresholds.json').read_text())
    out=dict(calibration=cal.id.nunique(),test=d.id.nunique(),test_cells=len(bg.groupby(['cell_x','cell_y'])),
             primary_cuts=cuts,calibration_alerts={m:int((cal.loc[cal.method==m,'score']>cuts[m]).sum()) for m in METHODS},
             oracle_medians=medians.to_dict('records'),paired=comparisons)
    (RES/'blind_summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    return counts


if __name__=='__main__':
    print(run().to_string(index=False))
