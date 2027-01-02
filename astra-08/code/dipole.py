"""Geometry and independent quadratures for a flat dipole.
The flux coordinate is m=nu/2. Angle and spheroidal calculations use
different variables. The last columns are exact estimates for omitted
series terms conditional on exact input; quadrature is floating point.
"""
from math import pi,sqrt,cos,sin,acos
from functools import lru_cache
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import roots_legendre
from transport import write

@lru_cache(None)
def gauss(n):
    x,w=roots_legendre(n)
    return (1+x)/2,w/2

def geometry(m,n):
    # A change of variable eta = 1 - (1-y)^3 resolves the endpoint.
    y,weights=gauss(n)
    eta=1.-(1.-y)**3
    Y=eta*eta
    wt=weights*3*(1-y)**2
    m=np.asarray(m)[...,None]
    xi=(1.-Y+np.hypot(1.-Y,2*m*eta))/(2*m)
    X=xi*xi
    R=xi/m
    B=4*X*Y/(X+Y)**2
    U=1+B*(R-1)
    integrand=np.sqrt(R*U)
    q=(X-Y)/(X+Y)
    # -m d log(integrand)/dm
    elasticity=.5*(1+q+B*((1+q)*R-2*q*q*(R-1))/U)
    length=integrand@wt
    speed=(integrand*elasticity)@wt
    return length,speed

def angles(m):
    # MMP eqs. (D.19)-(D.21) with d=1. Integrate a half and reflect.
    # On this half theta2 is a regular function of theta1.
    def fun(a):
        b=acos(cos(a)-2*m)
        db=sin(a)/sin(b)
        den=sin(b-a)
        dden=cos(b-a)*(db-1)
        dz=(cos(a+b)*(1+db)-sin(a+b)*dden/den)/(2*den)
        dr=(cos(a)*sin(b)+sin(a)*cos(b)*db-sin(a)*sin(b)*dden/den)/den
        return sqrt(dz*dz+dr*dr)
    return 2*quad(fun,0.,acos(m),epsabs=5e-12,epsrel=5e-12)[0]

def equilibrium(chi,f):
    return np.sum(gauss(len(f))[1]*((2*pi/(pi+chi*f))**2-1))

def invert(r,chi,n):
    # Bracket from the proven length bounds, use vector Newton.
    r=np.atleast_1d(r)
    assert np.min(r)>chi
    lo=.785*chi/r
    hi=np.minimum(np.ones_like(r),2.24*chi/r)
    m=(lo+hi)/2
    for _ in range(18):
        f,v=geometry(m,n)
        step=(chi*f-r)/(chi*v)
        left=step>0
        lo=np.where(left,m,lo)
        hi=np.where(~left,m,hi)
        b=m*(1+step)
        b=np.where((b>hi)|(b<lo),(lo+hi)/2,b)
        m=np.where(abs(step)<5e-15,m,b)
        if np.max(abs(step))<1e-14:break
    f,v=geometry(m,n)
    assert np.max(abs(chi*f/r-1))<6e-14
    return m,m/(chi*v)

def density(chi,S,n,N=1024,z=1.):
    j=np.arange(2,N+1,dtype=float)
    r=2*pi*j/z-pi
    m,w=invert(r,chi,n)
    factor=pi**2*(np.sinc((z-1)/2)/(z+1))**2
    terms=factor*(1-1/j**2)*2*w/(pi*S)
    tail=factor*4*sqrt(5)*chi/(pi*S)*z*z/(2*pi*pi*(2*N-z))
    return float(m[0]),float(w[0]),float(terms[0]),float(np.sum(terms)),tail

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    checks=[];rows=[];plot=[]
    for m in (.001,.005,.02,.05,.125,.25,.5,.8,.9,.98,.999):
        f,v=geometry(m,160)
        g=angles(m)
        step=m*1e-5
        def val(x):return geometry(x,128)[0]
        der=m*(val(m+2*step)-8*val(m+step)+8*val(m-step)-val(m-2*step))/(12*step)
        checks.append(dict(m=m,f=f,angular=g,relative=abs(g/f-1),
                       log_slope=v/f,fd_relative=abs(der/v-1)))
    assert max(row['relative'] for row in checks)<5e-11
    assert max(row['fd_relative'] for row in checks)<5e-9
    for n in (32,64,128,256,512):
        m=gauss(n)[0]
        f,v=geometry(m,n)
        assert np.min(v/f)>.49 and np.all(f*m>pi/4) and np.all(f*m<sqrt(5))
        S=lambda chi:equilibrium(chi,f)
        limit=brentq(S,0,pi,xtol=2e-14)
        for chi in (.25,.6,1.,1.5):
            s=S(chi)
            if s<0:continue
            for N in ((32,128,512,2048) if n>=128 else (32,)):
                a,b,c,d,h=density(chi,s,n,N)
                rows.append(dict(order=n,chi=chi,N=N,S=s,S_zero=limit,
                         m3=a,w3=b,P2=c,Psum=d,tail=h,full_cap=d+h))
        if n==512:
            print('S vanishes at',limit)
            for row in rows:
                if row['order']==512 and row['N']==2048:print(row)
            for chi in (.25,.6,1.):
                for u in np.linspace(.8,1.2,101):
                    a,b,c,d,h=density(chi,S(chi),96,256,sqrt(u))
                    plot.append(dict(chi=chi,u=u,m=a,w=b,P2=c,Psum=d,tail=h))
    write(out/'dipole_checks.csv',checks)
    write(out/'dipole.csv',rows)
    write(out/'dipole_plot.csv',plot)
    print('angular check',max(row['relative'] for row in checks),
          'differentiation',max(row['fd_relative'] for row in checks))
if __name__=='__main__':main(Path(sys.argv[1]))
