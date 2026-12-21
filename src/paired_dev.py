"""Paired uncertainty from resampling disjoint check windows, never individual pairs."""
import pandas as pd
import numpy as np
from .base import RES,rng,save
def analyze():
    d=pd.read_csv(RES/'filter_study.csv')
    d=d[d.stage=='check']
    samples=rng(720).integers(0,193,(4000,193))
    def measure(t):
        t=t.sort_values('field')
        if list(t.field)!=list(range(100,293)):raise ValueError('different windows')
        a=t[['both','close','matched','selected','unmatched','detections','archive_matches','reference']].values
        r=np.vstack([a.sum(0),a[samples].sum(1)])
        return dict(both=r[:,0]/r[:,1],clean_recall=r[:,2]/r[:,3],
                    unmatched_per_field=r[:,4]/193,archive_f1=2*r[:,6]/(r[:,5]+r[:,7]))
    base=measure(d[d.method=='Peaks'])
    raw=measure(d[(d.method=='Photutils')&(d.cut==0)])
    filt=measure(d[d.cut>0])
    summary={}
    for name,left,right in [('filtered_minus_peaks',filt,base),('filtered_minus_raw',filt,raw)]:
        summary[name]={}
        for key in base:
            a=left[key]-right[key]
            summary[name][key]=dict(change=a[0],interval=np.quantile(a[1:],[.025,.975]).tolist())
    return summary
if __name__=='__main__':save(RES/'paired_dev.json',analyze())
