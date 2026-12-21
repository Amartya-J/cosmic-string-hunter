from .inject import *
def main():
    im,m,sets=load()
    data=im,m,psfs(im)
    out=[]
    for i,where in enumerate(sets['dev'][20:50]):
        rec,a,mask,xy,rows,base,truth=trial(data,where,50000+i,.8,C['levels'][i%3],mixed=True,detail=True)
        for label,width in [('Baseline',1),('Half strip tolerance',.5),('No faint penalty',1),('Exclude partial flags',1)]:
            r=rows
            if label=='No faint penalty':
                r=[dict(v,weight=v['weight']*(4 if v['unresolved'] else 1)) for v in rows]
            if label=='Exclude partial flags':
                r=[dict(v,weight=0 if v['partial'] else v['weight']) for v in rows]
            p=base if label=='Baseline' else search(r,width)
            hit=assess(r,p,xy,truth)
            out.append(dict(kind='SIMULATED',role='dev',seed=rec['seed'],x=where[0],y=where[1],variant=label,
                hit=hit['hitB'],score=p['B']['score']))
    t=pd.DataFrame(out)
    assert set(zip(t.x,t.y))<=set(map(tuple,sets['dev']))
    assert len(t)==120 and t.groupby('variant').seed.nunique().eq(30).all()
    t.to_csv(RES/'ablation.csv',index=False)
    text=['# SIMULATED development ablations','','Thirty new mixed-splitting paths. Method B localization with two matched supports, before any alarm cut. Baseline and variants use the same realizations. No test tuning.','','| Setting | Located | Change in percentage points | Mean top score |','|---|---:|---:|---:|']
    base=t[t.variant=='Baseline'].hit.mean()
    for k,g in t.groupby('variant',sort=False):
        text.append(f'| {k} | {g.hit.sum()}/30 | {100*(g.hit.mean()-base):+.2f} | {g.score.mean():.3f} |')
    text+=['','Changes in raw score can also change the null distribution. These comparisons do not establish differences at a shared alarm rate.']
    (RES/'ablations.md').write_text('\n'.join(text)+'\n')
if __name__=='__main__':main()
