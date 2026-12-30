"""Overlapping Taylor disks for the whole angular circumference on the two branches.
The real window inside a disk is certified separately. Invoke in a fresh process.
"""
from fractions import Fraction as Q
import os,sys,json,time
from pathlib import Path
import numpy as np
from model import metadata,parse,CASE,FORM
from patch import Patch
import fold_verify as f
import fold_guess as g
from fold_bounds import Part
from atlas import read_atlas
if not __debug__:raise RuntimeError('Assertions required')
second=parse(CASE)==parse('20,.01,.9,64/81')
assert (second or parse(CASE)==parse('base')) and FORM=='short'

# angular center [10^-3 radians], terminal r [10^-4], number of r segments,
# number of subintervals for the analytic bound, weight index
entries=[
 (26,8980,8,6,0),(60,8550,8,6,0),(104,7900,8,6,1),
 (160,7200,7,6,1),(230,6350,6,6,1),(320,5400,6,5,2),
 (430,4480,5,5,2),(555,3600,5,5,3),(700,2840,4,5,3),
 (850,2240,4,5,4),(1010,1790,4,5,4),(1180,1430,4,5,4),
 (1360,1160,3,5,5),(1550,940,3,5,5),(1740,780,3,5,5),
 (1930,675,3,5,5),(2120,595,3,5,5),(2310,520,3,5,5),
 (2500,470,3,5,5),(2690,438,3,5,5),(2880,412,3,5,5),(3070,395,3,5,5)]
wc=[
'1 .14 .05 .05 .15 .02 .075 .67 .67 27 .21 .05 3.8 3.8 205 .14',
'1 .14 .04 .04 .15 .02 .07 .69 .69 31 .186 .052 3.9 3.9 219 .17',
'1 .09 .04 .04 .13 .02 .05 .79 .79 38 .127 .044 3.94 3.94 220 .17',
'1 .062 .03 .03 .12 .02 .034 1.03 1.03 54 .092 .036 4.1 4.1 230 .19',
'1 .051 .03 .03 .105 .02 .027 1.54 1.54 80 .079 .035 4.65 4.65 273 .218',
'1 .078 .048 .048 .18 .033 .041 1.65 1.65 90 .14 .05 4.95 4.95 304 .28']
def config(idx):
    c,j,n,k,w=entries[idx]
    if second:
        if idx==0:j=9150
        elif idx==1:j=8700
        elif idx==2:j=8040
        elif idx<5:j+=50
    f.weights[:]=list(map(Q,wc[w].split()))
    return Q(c,1000),Q(j,10000),n,k
def name(idx):return 'c%04d'%entries[idx][0]
def generate(path,target,idx,K=24,L=10):
    center,end,N,sub=config(idx)
    target=Path(target)
    target.mkdir(exist_ok=True,parents=True)
    p=Patch(path,32 if second else 40);assert p.hi==f.entry_time()
    start,_=g.initial(p,K,center)
    y=np.array([[float(u[i]) for i in range(K+1)] for u in start])
    op=g.Operator(K,L)
    for i in range(N):
        l,r=end*Q(i,N),end*Q(i+1,N)
        X=op.patch(y,l,r)
        assert np.isfinite(X).all()
        y=X.sum(axis=1)
        dt=np.dot(X[0,1:,0],np.arange(1,X.shape[1]))*N/float(end)
        np.savez(target/('f%02d.npz'%i),X=X,ends=np.array([l.numerator,l.denominator,r.numerator,r.denominator]))
        print(i,'t',y[0,0],'Tr',dt,'last',abs(X[:,-1]).max(),abs(X[:,:,-1]).max(),flush=True)
def certify(path,regular,predict,folder,idx):
    center,end,N,sub=config(idx)
    f.verify(path,regular,predict,folder,N,end,center,sub)
def main(task,path,regular,predict,folder,ind):
    idx=int(ind);label=name(idx)
    t=time.perf_counter()
    p=Path(predict)/label
    k=Path(folder)/label
    if task in ('gen','both'):generate(path,p,idx)
    if task in ('verify','both'):certify(path,regular,p,k,idx)
    print('sector',label,'done',time.perf_counter()-t,flush=True)
if __name__=='__main__':main(*sys.argv[1:])

