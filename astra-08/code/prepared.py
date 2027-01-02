"""Exact stress on a circle diffeomorphism and a symmetric finite packet.
 
This is a finite-delay integration. The asymptotic q(y) and its first
correction are used only in the comparisons, never in the time stepping.
The initial phase is chosen so the first-order exterior integral vanishes.
The source is a normalized sin^6 pulse, with either a fixed total budget
or a fixed incident packet. Times are read at the first far-end reception.
"""
from math import pi,sin,cos,sqrt,atan2,ceil,atan,atanh,exp
from pathlib import Path
import json,sys
import numpy as np
from numba import njit
from scipy.integrate import quad
from scipy.optimize import brentq
from transport import write

@njit(cache=True)
def lob(a,b,c,h):
    return h*(5*a+8*b-c)/24, h*(a+4*b+c)/6

@njit(cache=True)
def ceval(x,y,dx,dy,h,s):
    h0=(1-s)*(1-s)
    return (1+2*s)*h0*x+(3-2*s)*s*s*y+h*s*((1-s)*dy*(-s)+h0*dx)

@njit(cache=True)
def pending(t,width,eps):
    # half of the energy still to be injected in a sin^6 pulse
    if t>=width: return 0.
    z=pi*t/width
    return .5*eps*(1-(z-.75*sin(2*z)+.15*sin(4*z)-sin(6*z)/60)/pi)


@njit(cache=True)
def stress(z,freq,beta,kappa):
    # z is the shifted phase phi+h/2, freq=2k.
    a=beta*sin(freq*z)
    b=beta*cos(freq*z)
    return kappa*freq**2/4*(-a*(1+a/2)+4*a/(1+a)+6*b*b/(1+a)**2)

def prep(h,amp):
    k=2*pi/(pi+h)
    kappa=2/(pi*(k*k-1))
    beta=amp/(3*kappa*k*k)
    if abs(beta)>=1:raise ValueError("not an orientation preserving map")
    b=sqrt(1-beta*beta)
    cost=kappa*(pi+h)*k*k*beta**2*(4/(b*(1+b))-.5)
    Q=1+kappa*k*k*h
    return k,kappa,beta,cost,Q

@njit(cache=True)
def pdf(y,W):
    if y<=0 or y>=W:return 0.
    return 16/(5*W)*sin(pi*y/W)**6

@njit(cache=True)
def phase(z,h):
    return -2*atan2(z[0],z[2])/h

@njit(cache=True)
def source(y,table,N,v,ell,eps,h,W):
    # Early history indexed by y=tau_emit/h. Last 3 entries interpolate
    # emission time / h, inverse squared rate and incoming stress coefficient.
    if y<=0: return 1/pi,0.
    if y>=table[N,0]:return table[N,3],0.
    l=0; r=N
    while r>l+1:
        j=(l+r)//2
        if table[j,0]<y:l=j
        else:r=j
    i=max(0,min(l-1,N-3))
    u=0.; b=0.; g=0.
    for j in range(i,i+4):
        c=1.
        for k in range(i,i+4):
            if j!=k:
                c*=(y-table[k,0])/(table[j,0]-table[k,0])
        u+=c*table[j,1]
        b+=c*table[j,2]
        g+=c*table[j,3]
    return g, (.5*eps/h)*ell*pdf(u,W)*b

@njit(cache=True)
def rhs(t,z,h,eps,kappa,ell,W,table,N,K,d,freq,beta):
    # z = u,u',w,w', inventory of one direction, extracted half-energy
    y=phase(z,h)
    v=1/(z[0]**2+z[2]**2)
    g,f=source(y,table,N,v,ell,eps,h,W)
    if beta!=0. and y<=0.:
        g-=stress(pi+h*(y+.5),freq,beta,kappa)
    e=K-pending(t,h*W,eps)-z[4]-z[5]
    d[0]=z[1]; d[1]=.5*e*z[0]
    d[2]=z[3]; d[3]=.5*e*z[2]
    d[4]=kappa*e-g*v*v
    d[5]=f*v*v
    return e,v

@njit(cache=True)
def propagated(h,W,zeta,ell,n,kappa,Q,xmax,steptrace,beta,cost,compensate):
    # n panels across the delay. W must be integral for this implementation.
    step=h/n
    N=n*W
    table=np.zeros((N+1,4))
    table[0,2]=1.;table[0,3]=1/pi
    K=(h*h*zeta+cost*(1.-compensate))/2
    eps=Q+h*h*zeta-cost*compensate
    old=-kappa/2-1/pi
    hist=np.zeros((n,3))
    freq=4*pi/(pi+h)
    for ix in range(n):
        start=ix*step-h/2
        a0=old+stress(start,freq,beta,kappa)
        b0=old+stress(start+step/2,freq,beta,kappa)
        c0=old+stress(start+step,freq,beta,kappa)
        hist[ix,0],hist[ix,1]=lob(a0,b0,c0,step)
        hist[ix,2]=c0
    x=np.zeros(6);x[0]=1.;x[3]=.5;x[4]=np.sum(hist[:,1])
    excess=cost/2-(x[4]-h*old)
    table[0,3]=1/pi+kappa*excess-stress(-h/2,freq,beta,kappa)
    a=np.empty(6); b=np.empty(6); c=np.empty(6)
    m=np.empty(6); y=np.empty(6)
    steps=int(ceil(xmax/(h*step)))
    data=np.empty((steps//steptrace+4,7))
    rows=0
    werr=0.; merr=0.; loops=0; q0=0.;qp=0.; front=-1.; back=-1.; minq=1.e20
    for it in range(steps+1):
        t=it*step
        e,v=rhs(t,x,h,eps,kappa,ell,W,table,N,K,a,freq,beta)
        label=phase(x,h)
        slope=-2*(x[0]*x[1]+x[2]*x[3])*v/h
        werr=max(werr,abs(2*(x[0]*x[3]-x[2]*x[1])-1))
        if label>=0 and label<=table[N,0]:
            minq=min(minq,v/h**2)
        if it%steptrace==0 or it==steps or (it>N and label>=table[N,0]):
            data[rows,0]=t*h; data[rows,1]=label;data[rows,2]=v/h**2
            data[rows,3]=slope;data[rows,4]=e/h**2
            data[rows,5]=2*x[5]/(h*h); data[rows,6]=x[4]/(h*h)
            rows+=1
        if it==steps or (it>N and label>=table[N,0]):break
        pos=it%n
        omit1=hist[pos,0]; omit2=hist[pos,1]
        for i in range(6):
            m[i]=x[i]+.5*step*a[i]
            y[i]=x[i]+step*a[i]
        m[4]-=omit1;y[4]-=omit2
        err=1.
        for its in range(20):
            rhs(t+step*.5,m,h,eps,kappa,ell,W,table,N,K,b,freq,beta)
            e1,v1=rhs(t+step,y,h,eps,kappa,ell,W,table,N,K,c,freq,beta)
            err=0.
            for i in range(6):
                part,full=lob(a[i],b[i],c[i],step)
                z1=(x[i]-omit1 if i==4 else x[i])+part
                z2=(x[i]-omit2 if i==4 else x[i])+full
                err=max(err,abs(z1-m[i])/(1+abs(z1)),abs(z2-y[i])/(1+abs(z2)))
                m[i]=z1; y[i]=z2
            if err<1.5e-15:break
        loops=max(its,loops)
        if err>1e-12:raise ArithmeticError('packet iteration')
        e1,v1=rhs(t+step,y,h,eps,kappa,ell,W,table,N,K,c,freq,beta)
        if it<N:
            table[it+1,0]=2*atan2(y[2],y[0])/h
            table[it+1,1]=(it+1)/n
            table[it+1,2]=1/v1**2
            # flux at t+step-h, stored at the end of its corresponding panel
            table[it+1,3]=(kappa*e1-hist[pos,2])/(v1*v1)
            if table[it+1,0]<=table[it,0] or table[it+1,0]*h>=pi:
                raise ArithmeticError('emission not completed before front')
        hist[pos,0],hist[pos,1]=lob(a[4],b[4],c[4],step)
        hist[pos,2]=c[4]
        if pos==n-1:
            s=0.
            for j in range(n):s+=hist[j,1]
            merr=max(merr,abs(s-y[4]))
            y[4]=s
        if it>=N:
            later=phase(y,h)
            for j in range(2):
                tgt=table[N,0] if j==1 else 0.
                if label<tgt and later>=tgt:
                    lo=0.;hi=1.
                    for k in range(47):
                        f=(lo+hi)/2
                        u=ceval(x[0],y[0],x[1],y[1],step,f)
                        w=ceval(x[2],y[2],x[3],y[3],step,f)
                        if -2*atan2(u,w)/h<tgt:lo=f
                        else:hi=f
                    if j==0:
                        front=h*(t+f*step)
                        w0=ceval(x[2],y[2],x[3],y[3],step,f)
                        v0=ceval(x[3],y[3],a[3],c[3],step,f)
                        q0=1/(h*w0)**2;qp=-2*v0/(h*w0)
                    else:back=h*(t+f*step)
        x,y=y,x
    return front,back,minq,werr,merr,loops+1,data[:rows].copy(),table,q0,qp

def moments(y,W,n):
    if y<=0:return 0.
    return quad(lambda s:(y-s)**n*pdf(s,W),0.,min(y,W),epsabs=2e-13,epsrel=2e-13)[0]

def critical(eta=1.):
    y=brentq(lambda u:u+eta*moments(u,8.,1)-3.,0.,3.)
    z=(.25*(3-y)**2+eta*.25*moments(y,8.,2))
    A=1+eta*moments(y,8.,0)
    return y,z,A

def finite(h,n,xmax,eta,zeta,a,compensate,tag,drift=0.):
    k,kappa,beta,cost,Q=prep(h,a*h)
    zeta+=drift*h
    ret=propagated(h,8,zeta,eta,n,kappa,Q,xmax,max(1,round(.08*n/h**2)),
                       beta,cost,int(compensate))
    xf,xb,mq,we,ie,its,data,table,q0,qp=ret
    y,zc,A=critical(eta)
    z=zeta+(1-int(compensate))*cost/h**2
    dh=5/(6*pi)+8*a/15
    D=3+h*dh
    factor=1+2*h/pi
    scale=1-14*h/(3*pi)
    shift=scale*z
    front_corr=factor*(D**2/4-shift)
    qp_corr=-factor*D/2
    mq_corr=factor*((D-y)**2/4+eta*moments(y,8.,2)/4-shift)
    Xi=(3-y)*dh/2+14*zc/(3*pi)-(1-int(compensate))*pi*a*a/48-drift
    xbtarget=2*pi/sqrt(A*Xi) if Xi>0 else -1.
    label=data[-1,1]
    return dict(case=tag,h=h,panels=n,a=a,drift=drift,eta=eta,compensate=int(compensate),
       zeta_probe=zeta-int(compensate)*cost/h**2,zeta_total=z,cost=cost,ycrit=y,
       zcrit=zc,Xi=Xi,target=xbtarget,Xfront=xf,Xback=xb,scaled_back=xb*sqrt(h) if xb>0 else -1.,
       xstop=data[-1,0],label=label,gap=(y-label)/sqrt(h),gap_limit=2*sqrt(max(-Xi,0.)/A),Wlabel=table[-1,0],
       q0=q0,qp=qp,q0err=q0-front_corr,qperr=qp-qp_corr,
       minrate=mq,scaled_min=mq/h,mincorr=mq_corr,
       wronskian=we,inventory=ie,steps=its,extract_scaled=data[-1,5])

def run(out,short=False):
    out.mkdir(exist_ok=True,parents=True)
    y,zc,A=critical(1.)
    astar=4/pi*sqrt(zc-.005)
    print('critical constants',y,zc,A,astar,flush=True)
    cases=[]
    for h,n in ((.1,24),(.05,16),(.025,12),(.0125,10),(.00625,8)):
        if short and h<.025:break
        cases.append(finite(h,n,58./sqrt(h),1.,zc,0.,False,'vacuum-critical'))
        print('critical',h,*[cases[-1][s] for s in
             ('Xback','scaled_back','target','scaled_min','Xi','q0err','qperr','wronskian')],flush=True)
        if h>=.012:
            # A linear shift of zeta around threshold changes the sign of Xi.
            cases.append(finite(h,n,65./sqrt(h),1.,zc,0.,False,'shifted',.05))
            if h>=.025:
                cases.append(finite(h,n,60./sqrt(h),1.,.005,astar,False,'cost-critical'))
        if h in (.1,.05,.025):
            cases.append(finite(h,n*2,58./sqrt(h),1.,zc,0.,False,'refined'))
        if h>=.025:
            cases.append(finite(h,n,110./sqrt(h),.5,critical(.5)[1],0.,False,'half-critical'))
        for a in (0.,.08,.15,-.15):
            for comp in ((0,1) if a!=0. else (0,)):
                if h<.012 and a!=0.:continue
                if short and a<0.:continue
                r=finite(h,n,116.,1.,.005,a,comp,'same-total' if comp else 'same-probe')
                cases.append(r)
                if h>.049:print(r['case'],h,a,r['Xback'],r['label'],r['minrate'],r['mincorr'],flush=True)
        write(out/'prepared.csv',cases)
    for row in cases:
        if row['case'] in ('vacuum-critical','refined','half-critical','cost-critical','same-total'):
            assert row['Xback']>0
        assert row['wronskian']<1.e-7 and row['inventory']<1.e-10
    print('completed',len(cases),'finite-delay checks',flush=True)
    return cases
if __name__=='__main__':run(Path(sys.argv[1]),'--short' in sys.argv)
