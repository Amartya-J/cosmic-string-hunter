"""Resume at individual trials. The split and code fingerprint must match."""
import shutil,time
from .inject import *
from .base import *
def tail(scores,score):
    return (1+np.sum(np.asarray(scores)>=score))/(1+len(scores))
def check(bench):
    if len(bench['records'])!=10 or min(q['seconds'] for q in bench['records'])<=0:raise ValueError('time ten trials first')
    if shutil.disk_usage(ROOT).free<2e9 or sum(p.stat().st_size for p in (ROOT/'data').rglob('*') if p.is_file())>9.8e9:
        raise OSError('cache budget')
    return (C['trials'],C['controls']) if bench['seconds']*2000<1800 else (5,99)
def agreement(real,mock):
    out={}
    for k in ['sources','npairs','bin0','bin1','bin2','bin3','A','B']:
        a,b=real[k].mean(),mock[k].mean()
        # Distinct original sky blocks, not resampling replicates, control precision.
        g=mock.groupby(['x','y'])[k].mean()
        limit=max(.2*abs(a),2.58*np.hypot(real[k].sem(),g.sem()))
        out[k]=dict(observed=a,simulated=b,limit=limit,passed=bool(abs(a-b)<=limit))
    return dict(checks=out,passed=all(v['passed'] for v in out.values()))
def lock(sets):
    validate(sets)
    if json.loads((RES/'splits.json').read_text())!={k:v.tolist() for k,v in sets.items()}:raise ValueError('split drift')
    spec=dict(seed=C['seed'],splits=digest(RES/'splits.json'),files={k:digest(ROOT/'src'/k) for k in
        ['grid.py','fields.py','search.py','inject.py','base.py','ingest.py']},config=digest(ROOT/'configs/run_config.yaml'),
        recovery='6 deg, 0.6 arcsec, 2 distinct matches within 3 px per image',target=C['far'])
    key=hashlib.sha256(json.dumps(spec,sort_keys=True).encode()).hexdigest()[:12]
    path=RES/'lock.json'
    if path.exists() and json.loads(path.read_text())['id']!=key:raise ValueError('lock mismatch, use fresh output directory')
    if not path.exists():save(path,dict(id=key,**spec))
    return key
def main():
    bench=json.loads((RES/'benchmark.json').read_text())
    repeats,n=check(bench)
    im,m,sets=load()
    key=lock(sets)
    data=im,m,psfs(im)
    cache=OUT/key
    def one(name,i,where,seed,**kw):
        path=cache/f'{name}{i:04}.json'
        if not path.exists():
            start=time.perf_counter()
            result=trial(data,where,seed,**kw)
            save(path,dict(result,seconds=time.perf_counter()-start))
        row=json.loads(path.read_text())
        if (row['x'],row['y'],row['seed'])!=(*where,seed):raise ValueError('stale trial')
        if i%50==0:log(name,index=i)
        return row
    cal=sets['cal']
    blocks,untouched=cal[:-80],cal[-80:]
    controls=pd.DataFrame([one('mock',i,blocks[j],10000+i,mock=True)
        for i,j in enumerate(rng(91).integers(len(blocks),size=n))])
    real=pd.DataFrame([one('null',i,pt,20000+i) for i,pt in enumerate(untouched)])
    controls.to_parquet(OUT/'mock.parquet')
    real.to_parquet(OUT/'untouched.parquet')
    audit=agreement(real,controls)
    for method in 'AB':
        alarms=sum(tail(controls[method],s)<=C['far'] for s in real[method])
        audit[method]=dict(alarms=alarms,rate=alarms/len(real),per_arcmin2=alarms/real.area.sum())
    audit.update(mock=n,unique_blocks=len(controls.groupby(['x','y'])),real=len(real),area=real.area.sum())
    save(RES/'agreement.json',audit)
    role='test' if audit['passed'] else 'dev'
    log('validated',role=role)
    if role=='dev':(RES/'diagnostic.md').write_text('Control mismatch. Held-out run suspended. See agreement.json for failing bins. Investigate field heterogeneity on development data.\n')
    batch=[]
    for i in range(15*repeats):
        j=i%15
        where=sets[role][i%len(sets[role])]
        row=one(role,i,where,30000+i,d=C['splittings'][j%5],level=C['levels'][j//5])
        for method in 'AB':
            row['tail'+method]=tail(controls[method],row[method])
            row['recover'+method]=bool(row['hit'+method] and row['tail'+method]<=C['far'])
        batch.append(row)
    df=pd.DataFrame(batch)
    df['role']=role
    df.to_parquet(OUT/'trials.parquet')
    df.to_csv(RES/'trials.csv',index=False)
    pd.concat([controls,real]).to_csv(RES/'controls.csv',index=False)
    log('complete-grid',n=len(df))
