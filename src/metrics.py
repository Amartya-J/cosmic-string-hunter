"""Field-cluster uncertainty. Never count multiple realizations as new sky."""
import pandas as pd
from .grid import tail
from .base import *

def summary(g,seed=0):
    if len(g)==0:return dict(n=0,fields=0)
    b=g.groupby(['x','y']).agg(a=('recoverA','sum'),b=('recoverB','sum'),n=('seed','count'))
    vals=b.values
    sim=vals[rng(113,seed).integers(len(vals),size=(2000,len(vals)))].sum(axis=1)
    a,c=sim[:,0]/sim[:,2],sim[:,1]/sim[:,2]
    out=dict(n=len(g),fields=len(vals),both=int((g.recoverA&g.recoverB).sum()),
        just_A=int((g.recoverA&~g.recoverB).sum()),just_B=int((~g.recoverA&g.recoverB).sum()))
    for k,dist in zip(['A','B','delta'],[a,c,c-a]):
        hits=int(b.a.sum() if k=='A' else b.b.sum() if k=='B' else b.b.sum()-b.a.sum())
        out[k]=hits
        out[k+'_rate']=hits/len(g)
        lo,hi=np.quantile(dist,[.025,.975])
        # Cell-level draws have one trial per field. Wilson guards sparse end points.
        if len(vals)==len(g) and k!='delta':
            z=1.95996398454
            p=hits/len(g)
            den=1+z*z/len(g)
            mu=(p+z*z/(2*len(g)))/den
            margin=z*np.sqrt(p*(1-p)/len(g)+z*z/(4*len(g)**2))/den
            lo,hi=max(0,mu-margin),min(1,mu+margin)
        out[k+'_ci']=[float(lo),float(hi)]
    return out
def tables(df,controls):
    mc=controls[controls.kind=='SIMULATED']
    obs=controls[controls.kind=='OBSERVED']
    for k in 'AB':
        rates=[tail(mc[k],s) for s in df[k]]
        if not np.allclose(df['tail'+k],rates):raise ValueError('tail mismatch')
        if not (df['recover'+k]==(df['hit'+k]&(np.array(rates)<=C['far']))).all():raise ValueError('recovery mismatch')
    cells=[]
    for i,((level,split),g) in enumerate(df.groupby(['level','split'])):
        cells.append(dict(level=int(level),split=float(split),**summary(g,i+1),
             resolved=summary(g[g.resolved>=2],i+30)))
    report=dict(id=json.loads((RES/'lock.json').read_text())['id'],kind='SIMULATED',role=df.role.iloc[0],
        full=summary(df),resolved=summary(df[df.resolved>=2],66),cells=cells,
        mock=len(mc),untouched=len(obs),test_area_arcmin2=df.drop_duplicates(['x','y']).area.sum(),
        matched_pairs=df.resolved.sum(),single_matches=df.single.sum(),partial_pairs=df.partial.sum(),
        injected_pairs=len(df)*6,seconds_trials=df.seconds.sum(),seconds_controls=controls.seconds.sum())
    return report
def plot(report):
    s=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1020 390" width="1020" height="390"><rect width="100%" height="100%" fill="#0c1726"/><g font-family="sans-serif" fill="#dde9fa">']
    def label(x,y,v,size=13,color='#dce6f6'):
        s.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}">{v}</text>')
    label(28,34,'SIMULATED   /   Resolved paths recovered at the nominal 5% threshold',21)
    label(28,58,'Conditional on ≥2 resolved pairs   ·   95% Wilson intervals   ·   n below each separation')
    for i,level in enumerate(C['levels']):
        u=50+330*i
        label(u,96,['Faint','Intermediate','Bright'][i]+f'   /   {level} σ',16)
        for pc in [0,25,50,75,100]:
            y=288-pc*1.66
            label(u-37,y+4,f'{pc}%',11)
            s.append(f'<path d="M{u} {y}h276" stroke="#2a4054"/>')
        for j,c in enumerate(t for t in report['cells'] if t['level']==level):
            x=u+27+55*j
            label(x-9,308,c['split'])
            r=c['resolved']
            label(x-12,327,'n='+str(r['n']),11)
            if r['n']==0:continue
            for k,col,delta in [('A','#5fd7e8',-6),('B','#ffbf6a',6)]:
                l,h=r[k+'_ci']
                s.append(f'<path stroke="{col}" stroke-width="2" d="M{x+delta} {288-166*l}V{288-166*h}"/><circle fill="{col}" cx="{x+delta}" cy="{288-166*r[k+"_rate"]}" r="4"/>')
    label(28,368,'A   Geometry',14,'#5fd7e8')
    label(165,368,'B   Image similarity',14,'#ffbf6a')
    label(438,368,'Splitting (arcsec)',14)
    label(787,368,'Run   '+report['id'],13)
    return ''.join(s)+'</g></svg>'
def main():
    df=pd.read_parquet(OUT/'trials.parquet')
    c=pd.concat([pd.read_parquet(OUT/f'{k}.parquet') for k in ['mock','untouched']])
    report=tables(df,c)
    save(RES/'metrics.json',report)
    (RES/'recovery.svg').write_text(plot(report))
    log('summary',**report['resolved'])
if __name__=='__main__':main()
