"""Level 1 geometry test in a real development catalog. No pixel sensitivity."""
from .fields import *
def geometry(xy):
    plane=(xy-N/2)*S
    ij,d,angle=neighbors(plane)
    rows=[]
    for (i,j),r,a in zip(ij,d,angle):
        u,v=(plane[i]+plane[j])/2
        rows.append(dict(i=i,j=j,sep=r,mx=u,my=v,phi=a,weight=1.))
    return rows,search(rows)['A']
def main():
    dev=json.loads((RES/'dev.json').read_text())
    original=np.array(dev['xy'])
    injected=np.array([[x,y] for y in np.linspace(64,448,7) for x in [240,272]])
    combined=np.vstack([original,injected])
    _,before=geometry(original)
    rows,after=geometry(combined)
    _,removed=geometry(combined[:len(original)])
    correct=[k for k in after['indices'] if rows[k]['i']>=len(original) and rows[k]['j']==rows[k]['i']+1 and (rows[k]['i']-len(original))%2==0]
    if len(correct)<6 or before!=removed or after['score']<=before['score']:raise ValueError('failed catalog injection')
    out=dict(kind='SIMULATED',role='dev',x=dev['x'],y=dev['y'],truth_xy=injected,correct=correct,
        before=before,injected=after,removed=removed)
    save(RES/'catalog_check.json',out)
    frame=pd.DataFrame(rows)
    frame['kind']='SIMULATED'
    for k in ['i','j']:
        frame['fits_x_'+k],frame['fits_y_'+k]=(combined[frame[k]]+[dev['x'],dev['y']]).T
    frame.to_parquet(OUT/'catalog_injection.parquet')
    log('catalog-check',before=before['score'],recovered=len(correct),removed=removed['score'])
if __name__=='__main__':main()
