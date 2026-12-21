"""Offline figures using saved counts only. No plotly server or external fonts."""
from .metrics import *
def null_plot(m,r,a):
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1020 350" width="1020" height="350"><rect width="100%" height="100%" fill="#0c1726"/><g fill="#dde9fa" font-family="sans-serif">']
    def label(x,y,msg,size=12,color='#dde9fa'):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}">{msg}</text>')
    label(28,35,'Maximum path score per control field',21)
    label(28,62,f'SIMULATED   /   {len(m)} block resamples',14,'#5fd7e8')
    label(355,62,f'OBSERVED   /   {len(r)} untouched windows',14,'#ffbf6a')
    label(760,62,'Dashed line = strict cutoff',14)
    for j,k in enumerate('AB'):
        l=58+505*j
        edges=np.arange(0,29,2) if k=='A' else np.arange(0,3.01,.2)
        n=len(edges)-1
        w=425/n
        bins=np.r_[edges[:-1],np.inf]
        label(l,101,('A   /   Distinct pairs' if k=='A' else 'B   /   Sum of weights')+f"     ·     {a[k]['alarms']} / {len(r)} validation alarms",15)
        sets=[np.histogram(t[k],bins)[0]/len(t) for t in [m,r]]
        top=np.ceil(max(v.max() for v in sets)*10)/10
        for y in [0,.5,1]:
            pos=278-148*y
            label(l-43,pos+4,f'{100*y*top:.0f}%')
            out.append(f'<path stroke="#324256" d="M{l} {pos}h425"/>')
        for i in range(n):
            for p,col in enumerate(['#5fd7e8','#ffbf6a']):
                h=148*sets[p][i]/top
                out.append(f'<rect x="{l+w*(i+p*.45)}" y="{278-h}" width="{w*.42}" height="{h}" fill="{col}"/>')
            if i%2==0 or i==n-1:label(l+i*w-3,298,f'{edges[i]:g}'+('+' if i==n-1 else ''),11)
        cutoff=a[k]['require_strictly_above']
        out.append(f'<path d="M{l+w*cutoff/edges[1]} 115V278" stroke="white" stroke-width="2" stroke-dasharray="4 4"/>')
        label(l,329,f'Flag above {cutoff:.4g}   ·   Last bin includes larger scores',13)
    return ''.join(out)+'</g></svg>'
def main():
    c=pd.read_csv(RES/'controls.csv',float_precision='round_trip')
    m,r=c[c.kind=='SIMULATED'],c[c.kind=='OBSERVED']
    a=json.loads((RES/'calibration.json').read_text())
    (RES/'null.svg').write_text(null_plot(m,r,a))
    (RES/'recovery.svg').write_text(plot(json.loads((RES/'metrics.json').read_text())))
if __name__=='__main__':main()
