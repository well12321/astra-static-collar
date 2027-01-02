"""Riemann-sum resonances in a restricted flat dipole.
Right endpoints, not a claim about the number of four-dimensional states.
We compute the continuum prediction BEFORE solving the discrete equation.
All quadratures and roots here are floating-point convergence tests.
"""
from math import pi,sqrt,sin,cos,log,atan2
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq
from dipole import geometry,gauss,invert
from transport import write
a0=1/16
length=1-a0
chi0=.6

def D(r):return (2*pi/(pi+r))**2-1

def F(r):
    # Analytic continuation at r=pi using delta*cot(delta/2).
    d=r-pi
    return 4+3*D(r)-2*pi*(3*pi+r)/(pi+r)**2*np.cos(d/2)/np.sinc(d/(2*pi))

def continuum(chi,order=256):
    root,w=invert(3*pi,chi,order)
    a=float(root[0]);slope=1/(2*pi*float(w[0]))
    assert a0<a<1
    x,y=gauss(order)
    v=a0+length*x
    f,b=geometry(v,order)
    S=float(y@D(chi*f))
    rho=3/(16*length*S*slope)
    # Full principal value by subtracting the same simple pole at all m.
    # Also use a symmetric pair of subintervals as another quadrature.
    residue=3/(4*slope)
    pv=(length*y@(F(chi*f)-residue/(v-a))+residue*log((1-a)/(a-a0)))/(4*length*S)
    d=a-a0
    t=d*x
    residual=0.
    for sign in (1,-1):
        u=a+sign*t
        residual+=d*(y@F(chi*geometry(u,order)[0]))
    u=2*a-a0
    residual+=(1-u)*(y@F(chi*geometry(u+(1-u)*x,order)[0]))
    symmetric=residual/(4*length*S)
    phase=atan2(pi*rho,pv)/pi
    density=rho/(pv**2+(pi*rho)**2)
    return dict(order=order,chi=chi,alpha=a,S=S,b=slope,rho=rho,PV=pv,
                diff_PV=abs(pv-symmetric),phase=phase,nu_density=density,
                mass_per_cell=slope*density,scaled_mass=length*slope*density)

def sample(N,alpha,order=128):
    m=a0+length*np.arange(1,N+1)/N
    h=length/N
    j=int((alpha-a0)/h)
    assert j>0 and j<N
    f=geometry(m,order)[0]
    left=3*pi/f[j-1]
    right=3*pi/f[j]
    assert left<chi0<right
    def eq(z):return np.mean(F(z*f))
    pad=1.e-6*(right-left)
    assert eq(left+pad)<0<eq(right-pad)
    chi=brentq(eq,left+pad,right-pad,xtol=1e-17,rtol=1e-15)
    nearby=continuum(chi,order)
    r=chi*f
    d=D(r)
    t=np.tan(r/2)
    S=np.mean(d)
    c3=1+2/(pi*S)*np.mean(pi+pi**2*t-d*(pi**3/12+pi**2*r*(1+t*t)/4+pi**3*t*t/4))
    assert c3>0 and S>0
    mass=8/c3
    theta=(nearby['alpha']-m[j-1])/h
    pred=nearby['mass_per_cell']*h
    return dict(order=order,N=N,pole1=left,pole2=right,chi=chi,
            S=S,alpha=nearby['alpha'],theta=theta,phase=nearby['phase'],
            phase_difference=theta-nearby['phase'],Fmean=eq(chi),
            cubic=c3,mass=mass,scaled_mass=N*mass,pred_scaled=N*pred,
            slope_time=pi*mass/4,rel_diff=mass/pred-1)

def main(out):
    out.mkdir(parents=True,exist_ok=True)
    cs=[];ms=[]
    for order in (32,64,128,256,512):
        c=continuum(chi0,order)
        cs.append(c)
        assert c['diff_PV']<2e-6
    print('limit',cs[-1])
    a=cs[-1]['alpha']
    for order in (64,128,256):
        for N in (128,256,512,1024,2048,4096,8192,16384):
            row=sample(N,a,order)
            ms.append(row)
            if order==256:
                print(N,*('%.10g'%row[s] for s in
                     ('chi','theta','phase','mass','scaled_mass','rel_diff','Fmean')))
    write(out/'continuum.csv',cs)
    write(out/'mesh.csv',ms)
    assert abs(ms[-1]['rel_diff'])<.003
    assert abs(ms[-1]['phase_difference'])<.0001
    assert abs(cs[-1]['scaled_mass']/ms[-1]['scaled_mass']-1)<.02

if __name__=='__main__':main(Path(sys.argv[1]))
