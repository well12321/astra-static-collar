"""Causal reception with exactly the same incident odd component.

The step response is composed from the independent time-domain calculation
and compared with a spectral reconstruction. The predicted growing part
uses the exact integrated residence time, including a last partial crossing.
"""
from math import pi
from pathlib import Path
import sys,csv
from flint import arb
from scipy.signal import fftconvolve
import numpy as np
from transport import write

def read(path):
    with path.open(encoding='utf8') as f:return list(csv.DictReader(f))

def reconstruct(out,t):
    # Number parsing is for approximation only. Intervals are stored separately.
    rows=read(out/'spectrum.csv')
    E=np.zeros_like(t);T=np.zeros_like(t)
    j=t>=pi
    for item in rows:
        z=float(arb(item['omega']).mid());m=float(arb(item['weight']).mid())
        u=z*z
        if z==1:
            mass=m
            E+=m*(np.cos(t)-t/2*np.sin(t))
            T[j]+=m*(-pi/8*np.cos(t[j])+pi/4*(t[j]-pi/2)*np.sin(t[j]))
        else:
            E+=m*(u*np.cos(z*t)-np.cos(t))/(u-1)
            T[j]+=m*((pi/2)*np.cos(t[j])/(u-1)
                  -2*z*np.cos(pi*z/2)*np.sin(z*(t[j]-pi/2))/(u-1)**2)
        q=t[~j]
        # Causal non-shifted kernel for the first half orbit.
        if z==1:
            # J_z= (sin(z t)/z -sin(t))/(1-z^2)
            # d/du(u J_sqrt(u)) at 1
            T[~j]+=m*((1+q*q)*np.sin(q)-q*np.cos(q))/8
        else:
            T[~j]+=m*((z*np.sin(z*q)-u*np.sin(q))/(1-u)
                     -(.5*np.sin(q)-.5*q*np.cos(q)))/(u-1)
    return E,T,mass

def main(out):
    a=[r for r in read(out/'resonance_traces.csv') if r['case']=='odd']
    t,E,T=[np.array([float(r[key]) for r in a]) for key in ('t','E','T')]
    b,c,m=reconstruct(out,t)
    print('impulse residuals',np.max(abs(E-b)),np.max(abs(T-c)),m)
    assert np.max(abs(T-c))<5.e-6 and np.max(abs(E-b))<.008
    write(out/'trace_audit.csv',[dict(t=t[i],dE=E[i]-b[i],dT=T[i]-c[i])
                                 for i in range(len(t))])
    rows=[];plot=[]
    j=np.arange(len(t))//16
    n=np.arange(j[-1]+1)
    for label,surv in [('retained',np.ones_like(n,dtype=float)),
                     ('removed',np.where(n==0,1.,0.)),('leak-0.002',.998**n),
                     ('leak-0.01',.99**n),('leak-0.05',.95**n),
                     ('algebraic-0.5',1/np.sqrt(1+n)),
                     ('algebraic-1',1/(1+n)),('algebraic-2',1/(1.+n)**2)]:
        removed=-np.diff(surv)
        assert min(removed)>=0
        f=np.zeros_like(t);f[0]=1.
        f[16::16]=-(-1.)**n[1:]*removed
        H=pi*np.r_[0.,np.cumsum(surv)][j]+surv[j]*(t-j*pi)
        h=fftconvolve(f,t*np.sin(t))[:len(t)]
        assert max(abs(H*np.sin(t)-h))<2e-9
        y,z,dv,dw=[fftconvolve(f,v)[:len(t)] for v in (E,T,E-b,T-c)]
        Ee=-m/2*h;Te=m*pi/4*h
        norm=np.sum(abs(f))
        assert np.max(abs(z+pi/2*y))<=pi*norm+.035
        assert np.max(abs(y-Ee))<2.36 and np.max(abs(z-Te))<3.34
        for duration in (20,40,80,160,320):
            k=32*duration
            sl=slice(0,k+1)
            rows.append(dict(case=label,periods=duration,survival=surv[k//16],
                  residence=H[k],E_max=max(abs(y[sl])),T_max=max(abs(z[sl])),
                  predicted_T=max(abs(Te[sl])),E_resid=max(abs(y[sl]-Ee[sl])),
                  T_resid=max(abs(z[sl]-Te[sl])),E_direct_spectral=max(abs(dv[sl])),
                  T_direct_spectral=max(abs(dw[sl]))))
        print(label,*('%.7g'%rows[-1][key] for key in ['residence','T_max','predicted_T','T_resid']))
        for i in range(320):
            sl=slice(i*32,(i+1)*32)
            plot.append(dict(case=label,period=i+.5,
              E=max(abs(y[sl])),T=max(abs(z[sl])),prediction=max(abs(Te[sl]))))
    write(out/'reception.csv',rows)
    write(out/'reception_peaks.csv',plot)
if __name__=='__main__':main(Path(sys.argv[1]))
