"""Covariance checks with correlated fields at the two ends.

Independent implementations at a finite common spectral cutoff:
  1. Put the parity stress source into the original transfer function.
     Append a clock ODE and exponentiate the larger, non-normal matrix.
  2. Represent the bounded parts by rows of an orthogonal propagator.
The odd projection is a classical covariance test at fixed initial geometry.
It is not an asserted constrained quantum state. Units have total c=1,
so the rms outputs are sqrt(c) times the general result.
"""
from pathlib import Path
from math import sqrt,pi,exp
import csv,sys
import numpy as np
from scipy.linalg import expm
from transport import write,pair

def profile(key):
    w=pair()
    if key=='short':return np.array([.25]),np.array([1.])
    if key=='zero':return np.array([0.]),np.array([1.])
    if key=='tuned':return np.array([pi/4,25*pi/8]),np.array([1-w,w])
    if key=='exceptional':return np.array([0.,pi,3*pi,5*pi]),np.array([.6,.1,.15,.15])
    if key=='verylong':return np.array([.25,9.125*pi,21.875*pi]),np.array([.55,.3,.15])
    raise ValueError(key)

def data(key,sgn,n,d=.25):
    r,w=profile(key)
    k=2*pi/(pi+r);S=w@(k*k-1)
    lam=48/S
    kap=2*w/(pi*S)
    assert S>0
    D0=1+np.sum(kap*k*k*pi*r/(pi+r))
    z=[];err=0.
    for v,b,l,wt in zip(k,kap,pi+r,w):
        for j in range(2,n+1):
            a=v*j
            if abs(a-round(a))<1e-13:a=round(a)
            A0=(lam*v*v/(2*pi))**2*wt/12*j*(j*j-1)
            gate=exp(-d*d*a*a)
            if sgn==1:
                if a%2==0: continue
                fac=2*np.sin(pi*a/2)**2
                g2=4*b/l*fac*(1-1/j**2)
                var=lam/2*a**3*g2*gate
                exact=2*fac*A0*gate
            else:
                if a%2==1 and a!=1:continue
                fac=.5*pi**2*(np.sinc((a-1)/2)/(a+1))**2
                P=4*b/l*fac*(a*a-v*v)
                g2=P*a*a
                var=lam/2*a*P*gate
                exact=2*fac*A0*gate
            if var>1e-180:err=max(err,abs(var/exact-1))
            if g2>0:z.append((a,sqrt(g2),sqrt(var)))
    assert err<1e-11
    if not z:return None
    a,g,sigma=np.array(z).T
    m=len(a)
    # Each column is a standardized incoming quadrature. Rows are coefficients.
    U=np.column_stack((np.diag(sigma),np.zeros((m,m))))
    V=np.column_stack((np.zeros((m,m)),np.diag(sigma)))
    Z=U.sum(0)
    Ec=-(V/a[:,None]).sum(0) if sgn==1 else -(V*a[:,None]).sum(0)
    if sgn==-1:
        # Orthogonal projection removes one sine moment in the odd experiment.
        U-=np.outer(U@Z,Z)/(Z@Z)
        assert np.linalg.norm(U.sum(0))<1.e-11
    B=U if sgn==1 else U*(a*a-1)[:,None]
    C=V if sgn==1 else V*(a*a-1)[:,None]
    shift=int(sgn==1)
    N=1+shift+2*m
    G=np.zeros((N,N))
    if shift:G[1,0]=sqrt(D0)
    iu=1+shift+np.arange(m)*2
    iv=iu+1
    G[iu,0]=g;G[iv,iu]=a;G-=G.T.copy()
    def aux(energy,p,q):
        arr=np.zeros((N,2*m));arr[0]=energy
        arr[iu]=-p/g[:,None];arr[iv]=q/g[:,None]
        return arr
    raw=aux(Ec,B,C)
    scale=np.ones_like(a) if shift else a*a
    c1=aux(Ec,U*scale[:,None],V*scale[:,None])
    v=1/a if shift else a
    c2=aux(0,-V*v[:,None],U*v[:,None])
    # Nonskew verification. X''=output (even), X''+X=output (odd).
    # In the latter case E=output-X, in the first E=output+X.
    A=np.zeros((N+5,N+5));A[:N,:N]=G
    A[N,N+1]=1.;A[N+1,0]=1.;A[N+1,N]=-int(sgn==-1)
    A[N+2,N+3]=1.;A[N+3,N+2]=-1.;A[N+3,0]=-1.
    A[N+3,N]=-sgn
    A[N+4,N+2]=1.
    M1=sqrt(lam/2*(.5/d**2)**.5*exp(-.5))
    M3=sqrt(lam/2*(1.5/d**2)**1.5*exp(-1.5))
    L3=sqrt(M3**2+Ec@Ec)
    boundE=L3+M1/sqrt(D0) if sgn==1 else L3
    boundT=pi*M1/sqrt(D0) if sgn==1 else pi*L3+2*M1
    return G,c1,c2,D0,A,raw,boundE,boundT,err

def compare(case,sgn,n,t,d=.25):
    args=data(case,sgn,n,d)
    if args is None:
        assert sgn==1 and case=='zero'
        return None
    G,C1,C2,D0,A,R,LE,LT,we=args
    N=len(G)
    # E from C1 (+ q from C2 in the even case). T by direct integration of
    # bounded rows over one crossing, using Gauss-Legendre with enough nodes.
    raw=expm(t*A)[:,:N]@R
    old=expm((t-pi)*A)[N+4,:N]@R
    E=raw[0]+sgn*raw[N]
    T=-raw[N+4]+sgn*old
    vals,vec=np.linalg.eigh(1j*G)
    def row(i,times):
        return ((vec[i]*np.exp(-1j*np.outer(np.atleast_1d(times),vals)))@vec.conj().T).real
    e=(row(0,t)@C1)[0]
    pts,weights=np.polynomial.legendre.leggauss(max(80,int(np.max(abs(vals))*3)+20))
    dt=(1+pts)*pi/2
    if sgn==1:
        e+=((row(1,t)@C2)/sqrt(D0))[0]
        tau=(weights@(row(1,t-dt)@C2))*(pi/2)/sqrt(D0)
    else:
        tau=(weights*(1-np.cos(dt)))@(row(0,t-dt)@C1)*(pi/2)
        tau+=2*(row(0,t-pi)@C2)[0]
    norm=np.linalg.norm
    assert norm(e)<=LE+1e-9 and norm(tau)<=LT+1e-9
    return dict(case=case,parity=sgn,cut=n,time=t,d=d,
        rms_E=norm(e),rms_T=norm(tau),bound_E=LE,bound_T=LT,
        error_E=norm(E-e),error_T=norm(T-tau),weight_error=we)

def mismatch(out):
    # Unbalanced odd test with zero initial boundary energy. Only the
    # two free-stress moments enter the asymptotic rms slopes.
    r,w=profile('tuned')
    k=2*pi/(pi+r)
    D=k*k-1;S=w@D;lam=48/S
    a=k[:,None]*np.arange(2,181)
    g=2*w/(pi*S)
    P=(4*g/(r+pi))[:,None]*(a*a-k[:,None]**2)*.5*pi**2*(np.sinc((a-1)/2)/(a+1))**2
    T=np.tan(r/2)
    cubic=1+g@(pi+pi*pi*T-D*(pi**3/12+pi**2*r*(1+T*T)/4+pi**3*T*T/4))
    m=8/cubic
    rows=[]
    for d in (.1,.25,.5,1.):
        W=lam/2*P*a*np.exp(-(d*a)**2)
        C=sqrt(np.sum(W*a*a));Z=sqrt(np.sum(W))
        rows.append(dict(d=d,cos_moment=C,sin_moment=Z,
          E_sine=m*C/2,E_cosine=m*Z/2,T_sine=m*pi*C/4,T_cosine=m*pi*Z/4))
    write(out/'odd_mismatch.csv',rows)
    print('uncancelled odd moments',rows[1])

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for case in ('zero','short','tuned','exceptional','verylong'):
        for n in (12,24,48):
            for sgn in (1,-1):
                for t in (pi,20.,83.):
                    r=compare(case,sgn,n,t)
                    if r:rows.append(r)
                    if case=='tuned' and n==48 and t==20:print(r)
    outputs={k:max(row[k] for row in rows) for k in ('error_E','error_T','weight_error')}
    print(len(rows),outputs)
    assert max(outputs.values())<5e-7
    write(out/'noise.csv',rows)
    mismatch(out)
if __name__=='__main__':main(Path(sys.argv[1]))
