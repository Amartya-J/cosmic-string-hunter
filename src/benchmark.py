from time import perf_counter
import shutil
from .inject import *
def main():
    im,m,fields=load()
    data=im,m,psfs(im)
    stats=[]
    for i in range(10):
        start=perf_counter()
        row=trial(data,fields['dev'][i],i,C['splittings'][i%5],C['levels'][i%3],mixed=i==9)
        row['seconds']=perf_counter()-start
        stats.append(row)
        log('benchmark',trial=i,seconds=row['seconds'],sources=row['sources'],pairs=row['npairs'])
    avg=np.mean([r['seconds'] for r in stats])
    save(RES/'benchmark.json',dict(kind='SIMULATED',records=stats,seconds=avg,
        grid_estimate_s=avg*750,control_estimate_s=avg*999,free_gb=shutil.disk_usage(ROOT).free/1e9))
if __name__=='__main__':main()
