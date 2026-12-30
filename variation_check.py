"""Compare a conformal-plane Euler graph to the *original* 4-D action.
Direct metric inversion, Riemann curvature and a small imaginary
perturbation avoid the partial integrations used by equations.py.
Every field varies in both directions. The two sides need not solve
the field equations. This test has no role in the error bounds.
"""
import csv,sys
from pathlib import Path
import numpy as np
from numpy import sin,cos,exp,pi,einsum as eins
import equations as e
from fast import compile_array,Vfields,potential
if not __debug__:raise RuntimeError('Assertions required.')
a,eta=float(e.a),float(e.eta)
def dot(x,y):return eins('i...,i...->...',x,y)
def mv(A,x):return eins('ij...,j...->i...',A,x)
class Test:
    def __init__(self,m,h):
        self.m=m
        t,b=self.t,self.b=np.meshgrid(2*pi*np.arange(m)/m,2*pi*np.arange(m)/m,indexing='ij')
        k=np.fft.fftfreq(m)*m
        if m%2==0:k[m//2]=0
        self.w=(k[:,None],k[None,:])
        self.f=np.stack([.055*cos(b)-.075*sin(t),.08*sin(t+b)-.058*cos(b),.11*sin(t-b)+.033*cos(t),
                         h*(cos(t)-.61*sin(b)+.31*sin(t+b)),.44+.16*cos(t-b)+.07*sin(b)])
    def d(self,x,i):
        # FFT each real part separately, including the infinitesimal.
        if i>1:return np.zeros_like(x)
        def real(z):
            return np.fft.ifft(1j*self.w[i]*np.fft.fft(z,axis=i-2),axis=i-2).real
        if np.iscomplexobj(x):return real(x.real)+1j*real(x.imag)
        return real(x)
    def grad(self,x):return np.array([self.d(x,i) for i in range(4)])
    def original(self,f):
        u,n,p,s,y=f
        ds=self.grad(s);dy=self.grad(y)
        F=1+a*s+s*s/2
        M=exp(-2*u)*dot(ds,ds)
        m=M.copy()
        # Invert the map directly. X>0 on this test.
        for it in range(9):
            B=F+eta*m*m/4
            D=2*np.sqrt(eta/F)*np.arctan(m*np.sqrt(eta/(4*F)))
            m-=(m-M*(1+D*m))/(1-M*(D+eta*m/B))
        D=2*np.sqrt(eta/F)*np.arctan(m*np.sqrt(eta/(4*F)))
        g=-D*eins('i...,j...->ij...',ds,ds)
        for j,v in enumerate((exp(2*u),exp(2*u),exp(2*p),-exp(2*n))):g[j,j]+=v
        mat=np.moveaxis(g,(0,1),(-2,-1))
        inv=np.moveaxis(np.linalg.inv(mat),(-2,-1),(0,1))
        dg=self.grad(g)
        G=.5*eins('kl...,ijl...->kij...',inv,dg+dg.swapaxes(0,1)-dg.transpose(1,2,0,3,4))
        tr=eins('iik...->k...',G)
        Ric=sum(self.d(G[k],k) for k in range(4))-self.grad(tr)
        Ric+=eins('k...,kij...->ij...',tr,G)-eins('akj...,kia...->ij...',G,G)
        R=eins('ij...,ij...->...',inv,Ric)
        H=self.grad(ds)-eins('kij...,k...->ij...',G,ds)
        v=mv(inv,ds);W=mv(H,v)
        m2=dot(v,ds);j=dot(v,W)
        assert np.max(abs(m2-m))<1e-12 and np.min((F-3*eta*m*m/4).real)>.4
        L=eins('ij...,ij...->...',inv,H)
        # Use explicit determinant since generic complex slogdet loses the
        # tiny imaginary phase of negative eigenvalues.
        vol=exp(n+p+2*u)/np.sqrt(1+D*m)
        lag=vol*((F+eta*m2*m2/4)*R/2-(m2+s*s)/2+
                 eta*(dot(W,mv(inv,W))-j*L)-dot(mv(inv,dy),dy)/2-potential(y)[0])
        return lag.mean()
    def reduced(self):
        u,n,p,s,y=self.f
        t,b=self.d(self.f,0),self.d(self.f,1)
        tt,tb,bb=self.d(t,0),self.d(b,0),self.d(b,1)
        args=Vfields(self.f,t,b,tt,tb,bb)
        graph=compile_array([e.R1,e.small]+e.corr+e.rhs,36)
        L1,z,*rhs=graph(args)
        assert np.max(z)<.025
        F=1+a*s+s*s/2;C=a+s
        r=exp(n+p);E=exp(2*u)
        U,N,P,S,Y=np.stack([t,b],axis=1)
        X=N+P
        q=dot(S,S);h=dot(Y,Y);A=E*(s*s/2+args['V'])
        base=F*(dot(U,X)+dot(N,P))+C*dot(S,U+X)-(q+h)/2-A
        du,dn,dp,ds,dy=tt+bb
        var=np.stack([-F*(dn+dp+dot(X,X))-2*C*dot(X,S)-q-C*ds-2*A,
                      -F*(du+dp+dot(P,P))-C*dot(S,P)-C*ds-1.5*q-h/2-A,
                      -F*(du+dn+dot(N,N))-C*dot(S,N)-C*ds-1.5*q-h/2-A,
                      ds+dot(S,X)-E*s-C*(du+dn+dp+dot(N,N)+dot(P,P)+dot(N,P)),
                      dy+dot(X,Y)-E*args['Vp']])
        allvar=var+np.array(rhs[:5])
        # Put the trace-preconditioned residuals back into the source equations.
        d1,d2,d3,d4,d5=tt+bb-np.array(rhs[5:])
        recovered=np.stack([-F*(d2+d3)-C*d4,-F*(d1+d3)-C*d4,-F*(d1+d2)-C*d4,
                            d4-C*(d1+d2+d3),d5])
        assert np.max(abs(recovered-allvar))<1e-13
        return (r*(base+L1)).mean(),r*allvar,r*var,float(np.max(z))
    def run(self):
        L,der,wrong,z=self.reduced()
        ref=self.original(self.f)
        errors=[];missing=[]
        t,b=self.t,self.b
        for j in range(5):
            w=1+.81*sin(t+b)+cos(t)-.72*sin(b)+.56*cos(t-b)+.41*sin(2*t-b)
            step=1.e-24
            f=self.f.astype(complex)
            f[j]+=1j*step*w
            v=self.original(f).imag/step
            errors.append(abs(v-(der[j]*w).mean()))
            missing.append(abs(v-(wrong[j]*w).mean()))
        return [z,abs(L-ref),*errors,min(missing)]
def main():
    rows=[]
    for h in (.14,.25,.32):
        for m in (20,40,80):
            t=Test(m,h)
            r=t.run()
            print('h',h,'m',m,*[float(x) for x in r],flush=True)
            rows.append([h,m,*r])
            if m==80:
                assert max(r[1:-1])<2e-11 and r[-1]>1.e-9
    with (Path(sys.argv[1]) if len(sys.argv)>1 else Path('variation_check.csv')).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp)
        w.writerow('s_amp samples t_max action u n p s Y omit_eta_min'.split())
        w.writerows(rows)
if __name__=='__main__':main()
