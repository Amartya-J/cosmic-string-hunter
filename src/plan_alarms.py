"""Design sensitivity under hypothetical iid paired 5% alarms. No survey inputs."""
import numpy as np
from scipy.stats import beta
from .base import RES,save

SEED=890223
DRAWS=50000
SIZES=[180,500,1000,1500,2000,3000,4000,6000,8000,10000]


def cp(x,n,alpha):
    return (np.where(x==0,0.,beta.ppf(alpha/2,x,n-x+1)),
            np.where(x==n,1.,beta.ppf(1-alpha/2,x+1,n-x)))


def study():
    rng=np.random.default_rng(SEED)
    rows=[]
    for n in SIZES:
        count=np.arange(n+1)
        low,high=cp(count,n,.025)
        left,right=cp(count,n,.05)
        covers=(left<=.05)&(right>=.05)
        for discordance in [.02,.05,.08,.10]:
            # Columns are A only, B only, both, neither. Marginal probability is .05.
            d=discordance/2
            a,b,both,_=rng.multinomial(n,[d,d,.05-d,.95-d],size=DRAWS).T
            passes=(high[b]-low[a]<.02)&(high[a]-low[b]<.02)
            joint=passes&covers[a+both]&covers[b+both]
            rows.append(dict(n=n,discordance=discordance,interval_pass=passes.mean(),
                             both_conditions=joint.mean()))
    return dict(seed=SEED,draws_per_case=DRAWS,
                kind='SIMULATED iid pairs, fixed 5% rates, no sky or calibration uncertainty',
                zero_discordance_bound_at_180=1-.0125**(1/180),grid=rows)


if __name__=='__main__':
    save(RES/'alarm_design.json',study())
