"""Certified Taylor-disk envelopes in the partial hodograph.
The same integer algebra is used with nonnegative powers only.
An angular coefficient is stored in powers of theta/scale, scale=1/4.
"""
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from flint import arb,arb_poly
import math,json,time,sys
import hodograph as h
from fold_guess import scale
from algebra import Ball,real,coefficient,positiveceil,ratup
from depth import cover,symmetric,upper,lower,show
if not __debug__:raise RuntimeError('Assertions required.')

class Part:
    def __init__(self,path,i,even=True):
        with np.load(Path(path)/('f%02d.npz'%i),allow_pickle=False) as f:
            a,b,c,d=map(int,f['ends']);self.raw=f['X']
        self.lo=Q(a,b);self.hi=Q(c,d);self.h=self.hi-self.lo
        self.i=i
        assert self.h>0 and self.raw.shape[0]==16 and np.isfinite(self.raw).all()
        self.K=self.raw.shape[2]-1;self.L=self.raw.shape[1]-1
        self.polys=[[arb_poly([real(float(x)) for x in row]) for row in field.T] for field in self.raw]
        for j in range(16 if even else 0):
            # Reflection parity. This test is convenience only.
            assert np.max(abs(self.raw[j,:,int(j<11)::2]))<1.e-48
    def trange(self,l,r):
        assert 0<=l<=r<=1
        return (self.lo+l*self.h,self.lo+r*self.h)
def disk(arr):
    K,S,R,d=Ball.K,Ball.S,real(Ball.R),real(Ball.d)
    w=real(1);res=[0]*(2*K+1);err=real(0)
    for i,x in enumerate(arr):
        if i<=K:
            v,rr=coefficient(x,S)
            res[i+K]=v
        else:rr=abs(x)*S
        err+=w*(1+d*i)*rr
        w*=R
    return Ball(tuple(res),positiveceil(err))
def sqrt_ball(x):
    m=Q(x.constant_part(),x.S)
    assert m>0
    z=x*Q(1,m)-1
    r=z.bound()
    assert r<real(Q(1,2))
    n=0;c=[Q(1)]
    while r**(n+1)>real(Q('1e-23')):
        n+=1
        c.append(c[-1]*(Q(3,2)-n)/n)
        assert n<128
    p=type(x).const(c[-1])
    for q in c[-2::-1]:p=p*z+q
    return p.inflate(2*r**(n+1))*type(x).const(real(m).sqrt())

def matrix(v,n=5):
    assert len(v)%n==0
    return [v[i*n:i*n+n] for i in range(len(v)//n)]
def inverse(M):
    # Exact Gauss-Jordan identities with verified pivots over the disk algebra.
    A=[row+[Ball.const(int(i==j)) for j in range(5)] for i,row in enumerate(M)]
    for j in (0,1,2,4,3):
        inv=A[j][j].inv()
        A[j]=[v*inv for v in A[j]]
        A[j][j]=Ball.const(1)
        for i in range(5):
            if i==j:continue
            b=A[i][j]
            A[i]=[z-b*w for z,w in zip(A[i],A[j])]
            A[i][j]=Ball.const(0)
    return [row[5:] for row in A]
def solve(x,z,extra=False):
    W=sqrt_ball(x[5])
    n=Ball.const(0)
    data=h.use(Ball,x,z,[n]*5,W,h.linear,h.constant_tape)
    m=matrix(data[5:])
    im=inverse(m)
    q=[-sum((u*v for u,v in zip(row,data[:5])),n) for row in im]
    J=matrix(h.use(Ball,x,z,q,W,h.Jcols,h.Jtape),32)
    diff=[[-sum((u*v[j] for u,v in zip(row,J)),n) for j in range(32)] for row in im]
    tr=q[3]
    Dt=diff[3]
    L=q.copy();L[3]=Ball.const(-h.alpha)
    Dv=diff.copy();Dv[3]=[n]*32
    Du=[];Db=[]
    for i in range(5):
        Du.append([x[6+i]*Dt[j]+(tr if j==6+i else n) for j in range(32)])
        Db.append([z[6+i]*Dt[j]-z[0]*Dv[i][j]+(tr if j==22+i else n)-(L[i] if j==16 else n) for j in range(32)])
    if extra:return [Dt]+Du+Dv+Db,q,im
    return [Dt]+Du+Dv+Db,q
def box(part,l,r,radius,delta,k,eps):
    # eps are upper bounds for each component of the error in norm 1+delta*dtheta.
    Ball.configure(k,radius/scale,delta/radius,136)
    x=[];z=[]
    tau=cover(l,r)
    for i,pols in enumerate(part.polys):
        a=[p(tau) for p in pols]
        x.append(disk(a).inflate(eps[i]))
        z.append(disk([i*t*real(1/scale) for i,t in enumerate(a) if i]).inflate(eps[i]/delta))
    assert Ball.R>0 and Ball.d>0
    return x,z
def local(part,l,r,radius,delta,k,eps):
    x,z=box(part,l,r,radius,delta,k,eps)
    J,q=solve(x,z)
    mat=[[ratup(v.bound(),10**17) for v in row] for row in J]
    tr=q[3]
    q0=Q(tr.constant_part(),tr.S);qr=Q(tr.r,tr.S)
    return mat,(q0-qr,q0+qr)
def inputs(E):
    # First exploratory choice of individual radii.
    wa=[1,Q(1,5),Q(1,4),Q(1,4),Q(1,4),Q(1,4),Q(1,2),3,3,30,1,1,7,7,180,1]
    return [Q(E)/w for w in wa]
if __name__=='__main__':
    p=Part(sys.argv[1],int(sys.argv[2]))
    r=Q(sys.argv[3]);d=Q(1,100)
    E=Q(sys.argv[4]) if len(sys.argv)>4 else Q('1e-6')
    t=time.perf_counter()
    J,interval=local(p,Q(0),Q(1,4),r,d,5,inputs(E))
    s=np.array(J,dtype=float)
    power=s[:,16:]
    print('Tr',tuple(map(float,interval)),'normZW',max(abs(np.linalg.eigvals(power))),max(abs(np.linalg.eigvals(s[:,:16]))),'time',time.perf_counter()-t)
    np.save('demoJ.npy',s)
    for i,row in enumerate(power):
        if row.max()>1e-4:print(i,[(j,round(x.item(),6)) for j,x in enumerate(row) if x>5e-5])

