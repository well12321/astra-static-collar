"""Two-delay test in the transparent, two-boundary linear equations.
No spectral pole locations are used to advance the clocks. All times are
measured in units L. A unit odd impulse is a normalization of the derivative.
A split pulse is obtained by translating a second half impulse by pi.
"""
from math import pi, tan, exp, sin, cos
from pathlib import Path
import csv,sys
import numpy as np
from numba import njit
from mpmath import mp

def pair():
    with mp.workdps(65):
        r=[mp.pi/4,25*mp.pi/8]
        d=[(2*mp.pi/(mp.pi+x))**2-1 for x in r]
        F=[4+3*u-mp.pi*u*mp.tan(x/2) for u,x in zip(d,r)]
        w=F[0]/(F[0]-F[1])
        return float(w)

def coefficients(w):
    lengths=np.array([pi/4,25*pi/8])
    weights=np.array([1.-w,w])
    d=(2*pi/(pi+lengths))**2-1
    kappa=weights*(2/pi)/(weights@d)
    return kappa,kappa*d

@njit(cache=True)
def stage(y,old,out,kap,coup,sign,j,rhs):
    # Old rows are the two state variables a throat crossing ago,
    # the incoming old flux on each path, and the two loop echoes.
    # Flux histories are stored inside panels, including distinct
    # left and right limits at every jump.
    p=y[0];v=y[1];E=y[2]
    rhs[0]=v;rhs[1]=-p-E
    feedback=0.
    for i in range(2):
        o=kap[i]*(E-sign*old[j,1])-coup[i]*(p-sign*old[j,0])+old[j,4+i]
        out[j,i]=o
        feedback+=sign*old[j,2+i]-o
    rhs[2]=feedback;rhs[3]=p

@njit(cache=True)
def integrate(panels,cycles,kap,coup,sgn,keep):
    # Panel width pi/(8*panels). The lags in units of pi/8 are
    # 8 (interior), 2 and 25 (exterior), 10 and 33 (loops).
    h=pi/(8*panels)
    L=33*panels
    ring=np.zeros((L,3,4))
    angles=np.zeros(L)
    lag=np.zeros((3,6))
    flux=np.zeros((3,2))
    y=np.zeros(4);y[2]=1.
    half=np.zeros(4);end=np.zeros(4)
    a=np.zeros(4);b=np.zeros(4);c=np.zeros(4)
    n=cycles*16*panels
    rec=np.empty((n//keep+1,5));row=0
    its=0;errmax=0.
    for ix in range(n+1):
        back=(ix-8*panels)%L
        if ix%keep==0:
            rec[row,0]=ix*h;rec[row,1]=y[2];rec[row,2]=-y[3]+sgn*angles[back]
            rec[row,3]=y[0];rec[row,4]=y[1]
            row+=1
        if ix==n:break
        pos=ix%L
        for j in range(3):
            lag[j,0]=ring[back,j,0];lag[j,1]=ring[back,j,1]
            lag[j,2]=ring[(ix-2*panels)%L,j,2]
            lag[j,3]=ring[(ix-25*panels)%L,j,3]
            lag[j,4]=ring[(ix-10*panels)%L,j,2]
            lag[j,5]=ring[pos,j,3]
        stage(y,lag,flux,kap,coup,sgn,0,a)
        for k in range(4):
            half[k]=y[k]+.5*h*a[k]
            end[k]=y[k]+h*a[k]
        err=0.
        for it in range(20):
            stage(half,lag,flux,kap,coup,sgn,1,b)
            stage(end,lag,flux,kap,coup,sgn,2,c)
            err=0.
            for k in range(4):
                u=y[k]+h*(5*a[k]+8*b[k]-c[k])/24
                v=y[k]+h*(a[k]+4*b[k]+c[k])/6
                err=max(err,abs(u-half[k])/(1+abs(u)),abs(v-end[k])/(1+abs(v)))
                half[k]=u;end[k]=v
            if err<3.e-15:break
        if err>2.e-11:raise ArithmeticError('iteration did not converge')
        its=max(its,it+1);errmax=max(errmax,err)
        stage(half,lag,flux,kap,coup,sgn,1,b)
        stage(end,lag,flux,kap,coup,sgn,2,c)
        for k in range(2):
            ring[pos,0,k]=y[2*k]
            ring[pos,1,k]=half[2*k]
            ring[pos,2,k]=end[2*k]
        angles[pos]=y[3]
        for j in range(3):
            ring[pos,j,2]=flux[j,0];ring[pos,j,3]=flux[j,1]
        y,end=end,y
    return rec,its,errmax

def calculate(panels=32,cycles=320,sign=-1,change=0.):
    assert panels%2==0
    w=pair()+change
    kap,coup=coefficients(w)
    r,it,err=integrate(panels,cycles,kap,coup,sign,panels//2)
    t,E,T,P,A=r.T
    Et=.5*E.copy();Tt=.5*T.copy()
    Et[16:]+=.5*E[:-16];Tt[16:]+=.5*T[:-16]
    return t,E,T,Et,Tt,P,A
def reports(data,panel,kind,blocks):
    t,E,T,Es,Ts,P,A=data
    rows=[]
    for dur in blocks:
        sl=slice(0,32*dur)
        # A linear least-squares fit of sine and cosine amplitudes and slopes.
        # Unlike the peak fit this retains the sign of the secular derivative.
        x=t[sl];B=np.column_stack((np.sin(x),np.cos(x),x*np.sin(x),x*np.cos(x)))
        record={'case':kind,'panels':panel,'periods':dur}
        for key,vec in [('energy',E),('time',T),('split_E',Es),('split_t',Ts)]:
            ans=np.linalg.lstsq(B,vec[sl],rcond=None)[0]
            record[key+'_slope']=ans[2]
            record[key+'_quad']=ans[3]
            record[key+'_max']=np.max(abs(vec[sl]))
        rows.append(record)
    return rows

def write(p,rows):
    with p.open('w',encoding='utf8',newline='') as f:
        c=csv.DictWriter(f,list(rows[0]))
        c.writeheader();c.writerows(rows)
def main(out):
    out.mkdir(parents=True,exist_ok=True)
    tests=[];traces=[];saved=[]
    cases=[('odd',-1,0.),('even',1,0.),('lower',-1,-.025),('upper',-1,.025)]
    for name,sign,delta in cases:
        for n in ((8,16,32,64,128,256) if name=='odd' else (32,)):
            a=calculate(n,320,sign,delta)
            t,E,T,Es,Ts,P,A=a
            tests.extend(reports(a,n,name,(20,40,80,160,320)))
            print(name,n,*[tests[-1][k] for k in ('energy_slope','time_slope','time_max','split_t_max')],flush=True)
            if name=='odd':saved.append(a)
            if (name=='odd' and n==256) or (name!='odd' and n==32):
                for j in range(len(t)):
                    traces.append(dict(case=name,t=t[j],E=E[j],T=T[j],E_two=Es[j],T_two=Ts[j]))
    write(out/'resonance_windows.csv',tests)
    write(out/'resonance_traces.csv',traces)
    dif=[]
    for i,k in enumerate((8,16,32,64,128)):
        for block in (20,80,320):
            d={'m':k,'periods':block}
            for key,coarse,fine in zip(('energy','time','split_E','split_t','rate','accel'),saved[i][1:],saved[i+1][1:]):
                m=32*block+1
                d[key+'_max_diff']=np.max(abs(coarse[:m]-fine[:m]))
            dif.append(d)
    write(out/'resonance_refinement.csv',dif)
    print('finest pair maximum differences',dif[-1])

if __name__=='__main__':main(Path(sys.argv[1]))
