"""Exploratory only, deliberately unrelated time integration by DOP853.
Run as 'python survey.py output.csv [workers]'. Repeats use two cutoffs.
S stops at a small determinant, Y at >1.005/ell. Neither S nor a
time limit proves anything about a singularity or the maximal continuation.
"""
import os,sys,time,subprocess,csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
base=('20','.01','1','64/81')
def variants():
    seen=set()
    for j,values in enumerate([['20','8','10','15','25','30','40','60','100','0'],
                               ['0','.0025','.005','.0075','.009','.0105','.011','.012','.015','.02','.03','.05','.1'],
                               ['0','.25','.5','.7','.8','.9','.94','.96','.97','.98','.99','1.05','1.2'],
                               ['0','1/4','1/2','3/4','1','2','4']]):
        for v in values:
            x=list(base)
            x[j]=v
            if tuple(x) not in seen:
                seen.add(tuple(x))
                yield ','.join(x)
    for v in ['10,.005,1,64/81','20,.005,.9,64/81','20,.0025,.8,64/81','10,.01,.95,64/81',
              '20,.001,.5,64/81','20,.001,.3,64/81','30,.0075,.95,64/81']:
        yield v
def compute(K):
    from fast import dynamics,start0,normal
    import numpy as np
    from model import ell,ir
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    f=float(ell)
    t0=0.00025 if K<=6 else 0.000125
    dyn,sample=dynamics(K,4*K+4,8)
    initial=start0(t0,K)
    # Subtract the flat analytic solution so that angular errors are not
    # magnified solely by the known exterior torus.
    c=np.cos(np.linspace(0,2*np.pi,4*K+4,endpoint=False))
    b=-np.sin(np.linspace(0,2*np.pi,4*K+4,endpoint=False))
    def values(t,U):
        F,Ft,Fb,_,Ftb,Fbb=arr=sample(U)
        z=float(ir)*np.exp(-t)
        p=z*c;r=1+p
        F[2]+=np.log1p(p)
        Ft[2]-=p/r;Fb[2]+=z*b/r
        Ftb[2]-=z*b/r**2;Fbb[2]+=-p/r-z*z*b*b/r**2
        return arr
    from fast import angles
    matrix=angles(K,len(c))[-1]
    initial.reshape((2,5,K+1))[:,2,:]=0.
    def step(t,U):
        sol,mat,w=normal(values(t,U),8)
        p=float(ir)*np.exp(-t)*c
        sol[2]-=p/(1+p)**2
        return np.stack([U.reshape(2,5,K+1)[1],sol@matrix]).ravel()
    def det(t,U):return np.linalg.det(normal(values(t,U),8)[1]).min()-.2
    def ceiling(t,U):return 1.005-f*np.max(values(t,U)[0][4])
    det.terminal=ceiling.terminal=True
    stop=2.96
    sol=solve_ivp(step,(t0,stop),initial,method='DOP853',rtol=1e-11,atol=2.e-18,
                  dense_output=True,max_step=.05,events=[ceiling,det])
    te=sol.t[-1];y=sol.y[:,-1]
    arr=values(te,y)
    u=arr[0][0];S=arr[0][3];Y=arr[0][4]
    sol2,mat,w=normal(arr,8)
    which='error' if sol.status<0 else 'y' if len(sol.t_events[0]) else 'det' if len(sol.t_events[1]) else 'limit'
    tcrit=brentq(lambda t:ceiling(t,sol.sol(t))-.005,t0,te) if f*Y.max()>=1 else 0
    tip=np.max(abs(y.reshape((10,K+1))[:,-1]))
    return [K,which,te,tcrit,Y.min(),Y.max(),f*Y.max(),np.min(np.linalg.det(mat)),np.max(w),u.min(),S.min(),tip]
def sub(job):
    params,k=job
    env=dict(os.environ,ASTRA_MODEL=params,ASTRA_FORM='short',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
    call=subprocess.run([sys.executable,'-B',__file__,'single',str(k)],env=env,capture_output=True,text=True)
    if call.returncode:
        print('failed',params,k,call.stderr[-320:],flush=True)
        return [*params.split(','),k,'error']
    return [*params.split(','),*call.stdout.strip().split(',')]
def main(dest,workers):
    jobs=[(p,k) for p in variants() for k in (6,9)]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        with Path(dest).open('w',encoding='utf-8-sig',newline='') as fd:
            w=csv.writer(fd);w.writerow('R a ell eta modes event t_stop t_cross Y_min Y_max ellY_max min_det T_max u_min s_min last_mode'.split())
            for i,row in enumerate(pool.map(sub,jobs)):
                w.writerow(row)
                fd.flush()
                print(i,','.join(map(str,row[:8])),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='single':print(','.join(map(str,compute(int(sys.argv[2])))))
    else:main(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 2)

