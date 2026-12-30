"""Independent floating post-processing. It does not import the equation,
certificate or geometry code. Uses raw Y (not the square-root predictor),
a scalar solve for m, the arctan integral for D, Gauss-Legendre integration
and a ray tracing check of the previous z=0.45 sample in Gaussian coordinates.
Scientific notation here denotes ordinary double precision estimates.
"""
from pathlib import Path
import csv,sys,math
import numpy as np
from numpy.polynomial.polynomial import polyval,polyder
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
a=.01
eta=64/81
if not __debug__:raise RuntimeError('assertions required')
def D_of(m,F):
    return 2*np.sqrt(eta/F)*np.arctan(.5*m*np.sqrt(eta/F))
def Dphys(s,M):
    F=1+a*s+s*s/2
    if np.iscomplexobj(M) or np.iscomplexobj(s):
        m=M
        for _ in range(10):m=M*(1+m*D_of(m,F))
    elif M==0:m=0.
    else:
        r=brentq(lambda r:r-(1+(M*r)*D_of(M*r,F)),.9999,1.05,xtol=1.e-15)
        m=M*r
    return D_of(m,F)
class Part:
    def __init__(self,fn):
        with np.load(fn,allow_pickle=False) as f:
            i,j,k,l=f['ends']
            self.A=i/j;self.B=k/l;self.h=self.B-self.A
            if 'xs' in f:
                self.fold=False
                self.x=f['xs']
                self.Y=self.x[4].sum(axis=-1)
                self.long=self.x.sum(axis=-1)
                self.K=self.x.shape[2]//2
                self.modes=np.arange(-self.K,self.K+1)
            else:
                self.fold=True
                self.long=f['X'][:,:,0]
    def field(self,r):
        v=self.long
        if self.fold:
            t,u,n,p,s,Y=v[:6]
            return polyval(r,t),polyval(r,u),polyval(r,s),polyval(r,v[9]),polyval(r,Y),polyval(r,n),polyval(r,polyder(t))/self.h
        else:
            u,n,p,s,Y=v
            t=self.A+self.h*r
            return t,polyval(r,u)-t,polyval(r,s),polyval(r,polyder(s))/self.h,polyval(r,Y),polyval(r,n),1.
    def dlength(self,r):
        t,u,s,v,Y,n,dt=self.field(r)
        D=Dphys(s,np.exp(-2*u)*v*v)
        return dt*np.sqrt(np.exp(2*u)-D*v*v)
    def integrate(self,q,b=1.):
        x,w=np.polynomial.legendre.leggauss(q)
        return self.h*b/2*sum(wi*self.dlength(b*(xi+1)*.5) for xi,wi in zip(x,w))
    def eval(self,t,b):
        z=(t-self.A)/self.h
        m=self.modes
        cs=np.cos(m*b)
        sx=-m*np.sin(m*b)
        U=polyval(z,self.x.transpose((1,0,2)))
        u=U[0]@cs-t;s=U[3]@cs
        v=np.array([polyval(z,polyder(self.x[3]))@cs/self.h,U[3]@sx])
        D=Dphys(s,np.exp(-2*u)*(v@v))
        return np.exp(2*u)*np.eye(2)-D*np.outer(v,v),U[4]@cs
    def ray(self,t,y):
        b,v,z=y
        G,_=self.eval(t+0j,b)
        g=G.real
        h=1.e-24
        dg=np.array([self.eval(t+1j*h,b)[0].imag,self.eval(t,b+1j*h)[0].imag])/h
        w=np.array([1.,v])
        term=(w[0]*dg[0]+w[1]*dg[1])@w - .5*(w@dg@w)
        acc=-np.linalg.solve(g,term)
        return [v,acc[1]-v*acc[0],np.sqrt(w@g@w)]
def shoot(parts,cos=.6):
    y=np.array([np.arccos(cos),0.,0.])
    def stop(t,y):return y[2]-.45
    stop.terminal=True
    for p in parts:
        q=solve_ivp(p.ray,(p.A,p.B),y,method='DOP853',rtol=2.e-13,atol=5.e-16,events=stop,max_step=.025)
        y=q.y[:,-1]
        if q.status==1:
            b,v,z=y
            return q.t[-1],b,p.eval(q.t[-1],b)[1]
    raise AssertionError
def main(predict,dest):
    root=Path(predict);out=[]
    for case,front in [('main',None),('deep','fold'),('sharp','fold'),('other','foldother')]:
        items=[Part(f) for f in sorted((root/case).glob('seg*.npz'))]
        if front:items+=[Part(f) for f in sorted((root/front).glob('f*.npz'))]
        sample=shoot(items)
        if case!='other':assert abs(sample[2]-.047735)<1.e-6
        else:assert sample[2]>0
        for deg in [12,24]:
            z=0.;tip=None;turn=None
            for m in items:
                if m.fold:
                    td=polyder(m.long[0])
                    if polyval(0.,td)>0 and polyval(1.,td)<0:
                        r=brentq(lambda x:polyval(x,td),0.,1.)
                        t,u,s,ds,Y,n,dt=m.field(r)
                        tip=t,z+m.integrate(deg,r),Y,math.exp(n),m.A+m.h*r
                        break
                elif case!='other' and polyval(0.,m.Y)<1 and polyval(1.,m.Y)>1:
                    r=brentq(lambda x:polyval(x,m.Y)-1,0.,1.)
                    turn=m.field(r)[0],z+m.integrate(deg,r)
                z+=m.integrate(deg)
            assert (case=='main')==(tip is None)
            if case!='other':assert turn and abs(turn[1]-.901039524)<8e-9
            if tip:assert abs(tip[1]-(.90068614 if case=='other' else .90559317))<3e-8
            out.append([case,deg,*sample,*(turn or ['']*2),*(tip or ['']*5)])
            print(*out[-1],flush=True)
    with Path(dest).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow('case nodes t45 beta45 Y45 t1 distance1 ttip distancetip Ytip Ntip rtip'.split())
        w.writerows(out)
if __name__=='__main__':main(*sys.argv[1:])

