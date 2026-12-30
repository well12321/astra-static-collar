"""Floating-point routines for exploring the reduced equations, not used as proof."""
import numpy as np
from model import ell,ir
EL=float(ell)
from equations import (tags, fields, suffixes, names, corr, R1, small, tape, eqs, rhs, fdseries, a, eta)
from functools import lru_cache
def compile_array(outputs,order=11):
    lines=['def run(args):']
    graph=tape(outputs)
    for v,k,*args in graph:
        x=args[0]
        if k=='var':s="args["+repr(x)+"]"
        elif k=='num':s=repr(float(x))
        elif k in ('+','*'):s=str(x)+k+str(args[1])
        elif k=='exp':s="exp("+str(x)+")"
        elif k=='inv':s="1/"+str(x)
        else:
            c=fdseries(k[1:-1],int(k[-1]),order)
            s=repr(float(c[-1]))
            for f in reversed(c[:-1]):s=repr(float(f))+"+"+str(x)+"*("+s+")"
        lines.append("    "+str(v)+"="+s)
    lines.append("    return ["+",".join(str(v) for v in outputs)+"]")
    g={'exp':np.exp}
    exec('\n'.join(lines),g)
    return g['run']
def potential(Y):
    s=np.sqrt(Y)
    return 8*Y*s*(1-EL*Y)**2, 4*s*(1-EL*Y)*(3-7*EL*Y)
def Vfields(f,ft,fb,ftt,ftb,fbb):
    q={k+i:r[j] for j,k in enumerate(fields) for i,r in zip(suffixes,[f,ft,fb,ftt,ftb,fbb])}
    q['V'],q['Vp']=potential(q['y'])
    return q
def angles(K,points=None):
    theta=2*np.pi*np.arange(points or (3*K+3))/(points or (3*K+3))
    j=np.arange(K+1)
    c=np.cos(np.outer(j,theta))
    b=-j[:,None]*np.sin(np.outer(j,theta))
    d=-(j[:,None]**2)*c
    t=c.T*(2/len(theta))
    t[:,0]*=.5
    return theta,c,b,d,t
@lru_cache(None)
def fast_rhs(order):
    return compile_array(rhs+[small],order)
def normal(data,order=10):
    arr=[*data]
    m=len(arr[0][0])
    gen=np.vstack((np.zeros(5),np.eye(5)))
    arr[3]=gen.T[:,:,None]
    q=Vfields(*arr)
    vals=fast_rhs(order)(q)
    block=np.array([np.broadcast_to(u,(6,m)) for u in vals[:5]])
    mat=np.eye(5)[None,:,:]-(block[:,1:,:]-block[:,:1,:]).transpose((2,0,1))
    rhs0=block[:,0,:]-data[5]
    sol=np.linalg.solve(mat,rhs0.T[...,None])[:,:,0].T
    return sol,mat,vals[5]

def dynamics(K=7,points=None,order=10):
    theta,c,b,d,t=angles(K,points)
    def sample(F):
        f,ft=F.reshape((2,5,K+1))
        return (f@c,ft@c,f@b,None,ft@b,f@d)
    def evolve(time,F):
        sol,mat,w=normal(sample(F),order)
        return np.stack([F.reshape(2,5,K+1)[1],sol@t]).ravel()
    return evolve,sample
def start0(t0,K,R=None):
    ratio=float(ir) if R is None else 1/R
    theta,c,b,d,t=angles(K,max(8*K,48))
    h=np.cos(theta)
    pp=np.exp(-t0)*h*ratio
    z=0*h
    C=2/7*(1+h*ratio/(1+h*ratio))-2
    y=t0**4*(1+C*t0)
    f=np.stack([z-t0,z,np.log(1+pp),z,y])
    ft=np.stack([z-1,z,-pp/(1+pp),z,t0**3*(4+5*C*t0)])
    return np.stack([f@t,ft@t]).ravel()
if __name__=='__main__':
    from scipy.integrate import solve_ivp
    import time,sys
    t0=float(sys.argv[2]) if len(sys.argv)>2 else .00035
    K=int(sys.argv[1]) if len(sys.argv)>1 else 7
    tend=float(sys.argv[3]) if len(sys.argv)>3 else 2.1
    dyn,sample=dynamics(K)
    state=start0(t0,K)
    order0=time.perf_counter()
    sol=solve_ivp(dyn,(t0,tend),state,method='DOP853',rtol=3e-12,atol=1e-15,dense_output=True,max_step=.04)
    print(sol.message,sol.t[-1],time.perf_counter()-order0,sol.nfev,flush=True)
    for T in [0.2,0.4,0.598,0.8,1.,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2.,2.1,2.2,2.3,2.4,2.5,2.6,2.8,3.,sol.t[-1]]:
        if T>sol.t[-1]:continue
        f,ft,fb,_,ftb,fbb=ss=sample(sol.sol(T))
        z,mat,w=normal(ss)
        print('%.5f'%T,*(f'{x:.8g}' for x in [*np.min(f,axis=1),np.max(f[-1]),np.max(ft[-1]),np.min(ft[3]),np.max(w),np.min(np.linalg.det(mat)),np.max(np.abs(sol.sol(T).reshape((10,K+1))[:,-1]))]),flush=True)
