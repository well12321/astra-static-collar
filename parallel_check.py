"""Run complete polynomial residual estimates in separate processes."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys,time
import defect
from atlas import read_atlas
def run_job(arg):
    folder,atlas,out,i,D,K,b=arg
    defect.run(folder,atlas,out,[i],D,K,b)
    return i
def run(folder,atlas,out,workers=1,degree=None,modes=None,bits=107,select=None):
    begin=time.perf_counter()
    Path(out).mkdir(exist_ok=True)
    ids=sorted(set(row['segment'] for row in read_atlas(atlas)['records']))
    if select is not None:ids=[i for i in ids if i in select]
    args=[(folder,atlas,out,i,degree,modes,bits) for i in ids]
    if workers>1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            assert list(pool.map(run_job,args))==ids
    else:
        for q in args:run_job(q)
    print('Finished',len(ids),'patches',round(time.perf_counter()-begin,1),'seconds',flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]) if len(sys.argv)>4 else 1)

