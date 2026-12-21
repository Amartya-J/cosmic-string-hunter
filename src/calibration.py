"""Describe control distributions, ties and validation uncertainty."""
from scipy.stats import binomtest
from .grid import *
def report(mock,real):
    result=dict(kind='Simulated block controls vs untouched ACS',n_mock=len(mock),n_real=len(real),
                distinct=int(mock.groupby(['x','y']).ngroups),area_arcmin2=real.area.sum())
    for k in 'AB':
        scores=mock[k].values
        boundary=float(np.sort(scores)[-int(C['far']*(len(scores)+1))])
        alarms=real[k]>boundary
        low,high=binomtest(int(alarms.sum()),len(real)).proportion_ci()
        result[k]=dict(require_strictly_above=boundary,at_boundary=int(sum(scores==boundary)),
            mock_exceed=int(sum(scores>boundary)),alarms=int(alarms.sum()),validation_fraction=alarms.mean(),
            validation_ci=[low,high],alarms_per_arcmin2=alarms.sum()/real.area.sum(),
            per_arcmin2_ci=[v*len(real)/real.area.sum() for v in [low,high]])
        assert all(a==(tail(scores,s)<=C['far']) for a,s in zip(alarms,real[k]))
    return result
def main():
    m=pd.read_parquet(OUT/'mock.parquet')
    r=pd.read_parquet(OUT/'untouched.parquet')
    if set(zip(m.x,m.y))&set(zip(r.x,r.y)):raise ValueError('validation block reused')
    audit=report(m,r)
    save(RES/'calibration.json',audit)
    log('validation',n=len(r),A=audit['A']['alarms'],B=audit['B']['alarms'])
if __name__=='__main__':main()
