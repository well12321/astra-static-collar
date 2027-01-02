"""Regression tests for the analytic continuation and the Kubo weights.
A direct delayed formula, truncated positive sums, and symbolic identities
are separate calculations. No random sampling or network access.
"""
import numpy as np
import sympy as sp
from math import pi
from pathlib import Path
import json,sys
from vacuum import profile
from transport import write

def symbolic():
    x,s,a,k,g,b,c,q,y,t=sp.symbols('x s a k g b c q y t')
    z=sp.Symbol('z',positive=True)
    checks={}
    def ok(name,expr):
        assert sp.simplify(expr)==0,name
        checks[name]=True
    ok('static',sp.diff(q*q*sp.Symbol('C')+q/24-sp.pi*q/(6*(sp.pi+t*q)),q)
       -2*q*sp.Symbol('C')+(4*sp.pi**2/(sp.pi+t*q)**2-1)/24)
    ok('even_subtraction',(x+k*k)/(x+a*a)-k*k/a**2-x*(a*a-k*k)/(a*a*(x+a*a)))
    ok('odd_residues',(x+k*k)/((x+1)*(x+a*a))-
          (a*a-k*k)/((a*a-1)*(x+a*a))-(k*k-1)/((a*a-1)*(x+1)))
    ok('odd_refactor',1/x+(a*a-1)/(x+a*a)-(x+1)/x*(a*a/(x+a*a)))
    ok('odd_h',x/((x+1)*(x+a*a))-(a*a/(x+a*a)-1/(x+1))/(a*a-1))
    ok('timing_filter',s/(1+s*s)**2+sp.diff(1/(1+s*s),s)/2)
    ok('timing_partial_fraction',x/((x+1)**2*(x+a*a))-
          (a*a/(x+a*a)-1/(x+1))/((x+1)*(a*a-1)))
    ok('even_noise',(x+1)*(s*b+a*c-c*(x+a*a)/a)-
          (x+1)*s*(b-s*c/a)+(x+1)*c*(x-s*s)/a)
    F=(s*b+a*c)/(s*s+a*a)
    ok('odd_noise',-a*c+(a*a-1)*F-s*b+(s*s+1)*F)
    ok('odd_compensation',-s*s*F-(-s*b-a*c+a*a*F))
    ok('odd_primitive',s*(a*a*b-s*a*c)/(s*s+a*a)+a*c-a*a*F)
    ok('incident_moment',s*s/(s*s+1)*(q-b/s)-q+(q+s*b)/(s*s+1))
    ok('degenerate_energy',sp.limit((y**2*sp.cos(y*t)-sp.cos(t))/(y*y-1),y,1)
       -sp.cos(t)+t*sp.sin(t)/2)
    R=2*sp.cos(sp.pi*y/2)*sp.sin(y*(t-sp.pi/2))/(y*(1-y*y))
    ok('degenerate_time',sp.limit((y*y*R+sp.pi/2*sp.cos(t))/(y*y-1),y,1)
         +sp.pi/8*sp.cos(t)-sp.pi/4*(t-sp.pi/2)*sp.sin(t))
    # Series at i. T and r treated as independent coefficients.
    h,rr,d,T=sp.symbols('h r d T')
    P=sp.pi
    X=P*h/2-(P*h/2)**3/3
    Y=sp.I*T+rr*(1+T*T)*h/2
    H=2*X*(1-X*Y+X*X*Y*Y)
    R=sp.Poly(sp.expand(H*(d+2*sp.I*h+h*h)),h)
    ok('first_coefficient',R.nth(1)-P*d)
    ok('second_coefficient',R.nth(2)-sp.I*(2*P-P**2*d*T/2))
    ok('third_coefficient',R.nth(3)-(P+P**2*T-d*(P**3/12+P**2*rr*(1+T*T)/4+P**3*T**2/4)))
    # Boundary Noether charge along the common projective generators.
    v,A,Ap,App,f,fp,fpp=sp.symbols('v A Ap App f fp fpp')
    Q=(Ap/v+v)*f-A*fp+v*fpp
    D=lambda u:sp.diff(u,v)*A*v+sp.diff(u,A)*Ap+sp.diff(u,Ap)*App+v*(
        sp.diff(u,f)*fp+sp.diff(u,fp)*fpp-sp.diff(u,fpp)*fp)
    ok('charge_transport',D(Q)+D(-Ap+A**2/2-v**2/2)*f/v)
    # Geometry and density factor.
    eta,m=sp.symbols('eta m')
    mgeo=y*(1-eta**2)/(y*y-eta**2)
    dy=-sp.diff(mgeo,eta)/sp.diff(mgeo,y)
    ok('dipole_metric',(y*y-eta**2)*(1/(1-eta**2)+dy**2/(y*y-1))
       -y/mgeo*(1+4*y*y*eta**2/(y*y+eta**2)**2*(y/mgeo-1)))
    ok('elasticity',mgeo/(y*sp.diff(mgeo,y))+(y*y-eta**2)/(y*y+eta**2))
    ok('weight_density',4/(2*P*z/sp.sqrt(y))*y*(1-1/z**2)*P*z/y**sp.Rational(3,2)-2*(1-1/z**2))
    return checks

def values(key,cut,t):
    r,w=profile(key)
    k=2*pi/(pi+r);S=w@(k*k-1)
    kap=2*w/(pi*S)
    B=(4*kap*k*k/(pi+r)).sum()
    Y=1.+t*t+np.sum(kap*k*k*pi*r/(pi+r))
    K=1.
    x=t*t;z=np.exp(-pi*t);v=np.exp(-r*t)
    sigma=np.array([1.,-1.])[:,None]
    H=(1-sigma*z)*(1-sigma*v)/(1-z*v)
    N=t*(x+1)+(H*(x+k*k))@kap
    M=0.
    for j,b,l in zip(k,kap,pi+r):
        a=np.arange(2,cut+1)*j
        a2=a*a
        W=(2*b*pi**2/l)*(np.sinc(.5*(a-1))/(a+1))**2*(a2-j*j)
        K+=np.sum(W*a2/(x+a2))
        M+=np.sum(W)
        Y+=np.sum(8*b/l*np.sin(pi*a/2)**2*(1-j*j/a2)*x/(x+a2))
    err=lambda a,b:abs(a-b)/(1+abs(b))
    return dict(case=key,cut=cut,re=t.real,im=t.imag,
           even=err(t*Y,N[0]),odd=err(K*(x+1)**2/t,N[1]),
           sum_rule=abs(1+M-B)/B)
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    checks=symbolic()
    print('symbolic',len(checks))
    (out/'symbolic.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
    rows=[]
    for key in ('short','zero','tuned','exceptional','verylong'):
        for s in (.8,.03+.99j,.76+2j,.15+7.21j):
            for cut in (256,4096,65536):
                rows.append(values(key,cut,s))
    for k in ('even','odd','sum_rule'):
        a=[max(r[k] for r in rows if r['cut']==n) for n in (256,4096,65536)]
        print(k,*a)
        assert a[-1]<.001
    write(out/'identities.csv',rows)
if __name__=='__main__':main(Path(sys.argv[1]))
