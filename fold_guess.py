"""Uncertified bivariate predictor for the partial hodograph.
Fourier modes on the last full leaf are converted to local Taylor terms
around beta=0. Only the later interval check uses their error bounds.
"""
from pathlib import Path
from fractions import Fraction as Q
import math,sys,json,time
import numpy as np
import equations as e
import hodograph as h
from patch import Patch
from algebra import real
from model import ir
from flint import arb_poly,arb,arb_series,ctx
from continue_bound import value_arrays
if not __debug__:raise RuntimeError('Assertions required.')
scale=Q(1,4)
def initial(p,K,center=Q(0)):
    old=ctx.cap
    try:
        ctx.cap=K+4
        theta=arb_series([real(center),real(scale)])
        c=real(ir)*(-real(p.hi)).exp()
        flat=(1+c*theta.cos()).log()
        pt=-c*theta.cos()/(1+c*theta.cos())
        y0=arb_series([real(p.hi)])
        u=[];v=[];b=[]
        from functools import lru_cache
        @lru_cache(None)
        def trig(k):return (k*theta).cos()
        modes=value_arrays(p,1)
        for i,(x,z,m) in enumerate(modes):
            U=sum(trig(k)*x[m+k]*(1+int(k>0)) for k in range(m+1))
            V=sum(trig(k)*z[m+k]*(1+int(k>0)) for k in range(m+1))
            if i==0:U-=real(p.hi);V-=1
            if i==2:U+=flat;V+=pt
            u.append(U);v.append(V);b.append(U.derivative()/real(scale))
        return [y0]+u+v+b,modes
    finally:ctx.cap=old
def expr(degree):
    mapping={}
    for v,k,x,*u in h.constant_tape:
        if k=='var' or k=='num':w=v
        elif k.startswith('$'):
            c=e.fdseries(k[1:-1],int(k[-1]),degree)
            w=e.enc(c[-1])
            for p in c[-2::-1]:w=w*mapping[x]+p
        elif k in ('+','*'):w=e.op(k,mapping[x],mapping[u[0]])
        else:w=e.op(k,mapping[x])
        mapping[v]=w
    roots=[mapping[v] for v in h.linear]
    return e.tape(roots),roots
def product(a,b):return np.convolve(a,b)[:len(a)]
def mixed(a,b,k):return sum(product(a[j],b[k-j]) for j in range(k+1))
def applyzero(x,kind):
    h=x[0];z=x.copy();z[0]=0
    v=z*0
    if kind=='inv':ratio=-z/h;v[0]=1/h;coeff=lambda i:1
    elif kind=='exp':ratio=z;v[0]=np.exp(h);coeff=lambda i:1/i
    elif kind=='sqrt':ratio=z/h;v[0]=np.sqrt(h);coeff=lambda i:(1.5-i)/i
    else:raise ValueError(kind)
    y=v.copy()
    for i in range(1,len(x)):
        v=product(v,ratio)*coeff(i)
        y+=v
    return y
def tangent(x):
    d=np.zeros_like(x)
    d[...,:-1]=x[...,1:]*np.arange(1,x.shape[-1])/float(scale)
    return d
def solver(mat):
    m=np.linalg.inv(mat[:,:,0])
    def solve(v):
        u=np.zeros_like(v)
        for k in range(v.shape[1]):
            z=v[:,k]-np.einsum('ijl,jl->i',mat[:,:,1:k+1],u[:,0:k][:,::-1])
            u[:,k]=m@z
        return u
    return solve
class Operator:
    def __init__(self,K,L,degree=9):
        ops,roots=expr(degree)
        self.K=K;self.L=L
        self.buf=np.zeros((len(ops),L+1,K+1))
        ids={v:i for i,(v,*_) in enumerate(ops)}
        self.steps=[]
        self.roots=[ids[v] for v in roots]
        for v,k,x,*u in ops:
            y0=self.buf[ids[v]]
            if k=='var':self.steps.append(('v',y0,x,None))
            elif k=='num':y0[0,0]=float(x)
            elif k in ('inv','exp'):self.steps.append((k,y0,self.buf[ids[x]],None))
            elif k=='+':self.steps.append(('+',y0,self.buf[ids[x]],self.buf[ids[u[0]]]))
            elif k=='*':
                y=u[0]
                if e.nodes[x.id][1]=='num':self.steps.append(('s',y0,float(e.nodes[x.id][2]),self.buf[ids[y]]))
                elif e.nodes[y.id][1]=='num':self.steps.append(('s',y0,float(e.nodes[y.id][2]),self.buf[ids[x]]))
                else:self.steps.append(('*',y0,self.buf[ids[x]],self.buf[ids[y]]))
            else:raise ValueError(k)
    def step(self,n,args):
        for op,y,a,b in self.steps:
            if op=='+':y[n]=a[n]+b[n]
            elif op=='*':y[n]=mixed(a,b,n)
            elif op=='s':y[n]=a*b[n]
            elif op=='v':y[n]=args[a]
            elif not n:y[0]=applyzero(a[0],op)
            elif op=='inv':y[n]=-product(y[0],mixed(a[1:],y,n-1))
            elif op=='exp':y[n]=sum(i*product(a[i],y[n-i]) for i in range(1,n+1))/n
        return self.buf[self.roots,n,:]
    def patch(self,init,l,r):
        step=float(r-l);L=self.L;K=self.K
        X=np.zeros((16,L+2,K+1))
        Z=np.zeros_like(X)
        X[:,0]=init
        W=np.zeros_like(X[0])
        deltas=np.zeros((5,L+1,K+1))
        for n in range(L+1):
            Z[:,n]=tangent(X[:,n])
            if not n:
                W[0]=applyzero(X[5,0],'sqrt')
                inv=applyzero(W[0],'inv')
            else:W[n]=product(inv,X[5,n]-sum(product(W[i],W[n-i]) for i in range(1,n)))*.5
            def args():
                return dict(zip(h.xn+h.zn+h.qn+['root'],[*X[:,n],*Z[:,n],*deltas[:,n],W[n]]))
            v=self.step(n,args())
            if not n:
                P=v[5:].reshape((5,5,K+1))
                solve=solver(P)
            delta=solve(-v[:5]);deltas[:,n]=delta
            vv=self.step(n,args())
            assert np.max(abs(vv[:5]))<1e-8
            T=deltas[3]
            vel=deltas.copy();vel[3]*=0;vel[3,0,0]=-float(h.alpha)
            rate=step/(n+1)
            X[0,n+1]=rate*T[n]
            X[6:11,n+1]=rate*vel[:,n]
            for i in range(5):
                X[1+i,n+1]=rate*mixed(X[6+i],T,n)
                X[11+i,n+1]=rate*(mixed(Z[6+i],T,n)-mixed(Z[0],vel[i],n))
        return X
def run(path,num,dest,K=24,L=10,N=8):
    t0=time.perf_counter()
    target=Path(dest);target.mkdir(exist_ok=True)
    p=Patch(path,num)
    start,modes=initial(p,K)
    y=np.array([[float(u[i]) for i in range(K+1)] for u in start])
    op=Operator(K,L)
    for i in range(N):
        l,r=Q(i,N),Q(i+1,N)
        X=op.patch(y,l,r)
        assert np.isfinite(X).all()
        y=X.sum(axis=1)
        dt=np.dot(X[0,1:,0],np.arange(1,X.shape[1]))*N
        np.savez(target/('f%02d.npz'%i),X=X,ends=np.array([l.numerator,l.denominator,r.numerator,r.denominator]))
        print(i,'r',float(r),'t',y[0,0],'Tr',dt,'s_t',y[9,0],'Y',y[5,0],
              'last',abs(X[:,-1,:]).max(),abs(X[:,:,-1]).max(),'time',round(time.perf_counter()-t0,1),flush=True)
    (target/'predictor.json').write_text(json.dumps(dict(index=num,K=K,L=L,steps=N,scale=str(scale),alpha=str(h.alpha))),encoding='utf8')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),sys.argv[3],*map(int,sys.argv[4:]))

