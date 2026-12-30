"""Diagnostic in the original physical 4-D metric, without reduced equations.
We evaluate the original Lagrangian at 42 independent jet slots and use
complex-step differentiation for the variational partials. Spatial derivatives
of those partials use separate small offsets, so this is NOT part of the
enclosure. Two offset sizes and an omitted-term control are recorded.
"""
from pathlib import Path
from fractions import Fraction as Q
from flint import arb,acb,arb_series,ctx
import csv,sys,math
from patch import Patch
from algebra import real
from model import a,eta,ell,ir
if not __debug__:raise RuntimeError('Assertions required.')
pairs=[(0,0),(0,1),(1,1),(2,2),(3,3)]
support=[(i,j) for i in range(4) for j in range(4) if i==j or i+j==1]
slots=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
def metric_jet(p,t,b):
    """Real jets in the physical metric at an arbitrary real point."""
    old=ctx.cap
    ctx.cap=3
    try:
        tau=(t-real(p.lo))/real(p.h)
        coeff={}
        for name in ('u','n','p','s','w','st'):
            v=[]
            for j in range(3):
                v.append([z(tau) for z in p.polys[name]] if not j else [z.derivative()(tau) for z in tmp])
                if j==0:tmp=p.polys[name]
                else:tmp=[z.derivative() for z in tmp]
            coeff[name]=v
        def one(i,j):
            x=arb_series([t,i]);beta=arb_series([b,j])
            y=real(i/p.h)
            f=[(k*beta).cos()*(1+int(k!=0)) for k in range(p.K+1)]
            fb=[(-2*k)*(k*beta).sin() for k in range(p.K+1)]
            def val(key,angular=False):
                v=coeff[key];m=f if not angular else fb
                return sum(arb_series([x0,x1*y,x2*y*y/2])*c for x0,x1,x2,c in zip(*v,m))
            u=val('u')-x;n=val('n')
            pp=val('p')+(1+real(ir)*(-x).exp()*beta.cos()).log()
            s=val('s');Y=val('w')**2
            st=val('st');sb=val('s',True)
            F=1+real(a)*s+s*s/2
            M=(-2*u).exp()*(st*st+sb*sb)
            m=M
            eta0=real(eta)
            z=(eta0/F).sqrt()
            for _ in range(5):
                D=2*z*(m*z/2).atan()
                B=F+eta0*m*m/4
                m=m-(m-M*(1+D*m))/(1-M*(D+eta0*m/B))
            D=2*z*(m*z/2).atan()
            E=(2*u).exp()
            return [E-D*st**2,-D*st*sb,E-D*sb**2,(2*pp).exp(),-((2*n).exp()),s,Y]
        q,r,w=(one(i,j) for i,j in ((1,0),(0,1),(1,1)))
        return [[f[0],f[1],g[1],2*f[2],h[2]-f[2]-g[2],2*g[2]] for f,g,h in zip(q,r,w)]
    finally:ctx.cap=old
def lag(jets,remove=False,diagnostic=False):
    # Jets of the five metric entries, s, Y. A constant rescaling of the
    # azimuthal coordinate removes the exterior major radius.
    z=acb(0)
    g={}
    for k,(i,j) in enumerate(pairs):
        g[i,j]=g[j,i]=jets[k]
    def d(i,j,r=None,s=None):
        row=g.get((i,j))
        if row is None:return z
        if r is None:return row[0]
        if r>1:return z
        if s is None:return row[1+r]
        return row[3+r+s] if s<=1 else z
    det=d(0,0)*d(1,1)-d(0,1)**2
    inv={(0,0):d(1,1)/det,(1,1):d(0,0)/det,(0,1):-d(0,1)/det,
         (1,0):-d(0,1)/det,(2,2):1/d(2,2),(3,3):1/d(3,3)}
    C={(i,j,k):(d(i,j,k)+d(i,k,j)-d(j,k,i))/2 for i in range(4) for j in range(4) for k in range(4)}
    def R(i,j,k,l):
        x=(d(i,l,j,k)+d(j,k,i,l)-d(i,k,j,l)-d(j,l,i,k))/2
        return x+sum(v*(C[m,i,l]*C[n,j,k]-C[m,i,k]*C[n,j,l]) for (m,n),v in inv.items())
    scalar=sum(v*w*R(i,j,k,l) for (i,k),v in inv.items() for (j,l),w in inv.items())
    vol=(-det*d(2,2)*d(3,3)).sqrt()
    ds=jets[5][1:3]+[z,z];dy=jets[6][1:3]+[z,z]
    v=[sum(inv.get((i,j),z)*ds[j] for j in range(2)) for i in range(4)]
    H={(i,j):(jets[5][3+i+j] if i<2 and j<2 else z)-
       sum(v[k]*C[k,i,j] for k in range(2)) for i in range(4) for j in range(4)}
    Hw=[sum(H[i,j]*v[j] for j in range(2)) for i in range(4)]
    tr=sum(vv*H[i,j] for (i,j),vv in inv.items())
    j=sum(x*y for x,y in zip(Hw,v))
    m=sum(x*y for x,y in zip(ds,v))
    H2=sum(vv*Hw[i]*Hw[j] for (i,j),vv in inv.items())
    y2=sum(vv*dy[i]*dy[j] for (i,j),vv in inv.items())
    s=jets[5][0];y=jets[6][0]
    F=1+real(a)*s+s*s/2
    extra=real(eta)*(m*m*scalar/8+H2-j*tr)
    pot=8*y*y.sqrt()*(1-real(ell)*y)**2
    density=F*scalar/2-(m+s*s+y2)/2-pot+(0 if remove else extra)
    if diagnostic:
        tide=-R(3,0,3,0)/(d(3,3)*d(0,0))
        return vol.real,tide.real,scalar.real
    return vol*density
def check(p,t,b,degree,remove=False):
    """Spatial offsets are in the polynomial, not clamped to the piece."""
    delta=real(Q(1,10**degree))
    eps=real(Q(1,10**28))
    cache={(i,j):[[acb(v) for v in row] for row in metric_jet(p,t+i*delta,b+j*delta)]
                       for i in (-1,0,1) for j in (-1,0,1)}
    def partial(k,slot,i,j):
        data=cache[i,j]
        old=data[k][slot]
        data[k][slot]=old+acb(0,eps)
        try:return lag(data,remove).imag/eps
        finally:data[k][slot]=old
    vol,tide,scalar=lag(cache[0,0],diagnostic=True)
    errors=[]
    for k in range(7):
        f=lambda q,i,j:partial(k,q,i,j)
        u=f(0,0,0)
        u-=(f(1,1,0)-f(1,-1,0)+f(2,0,1)-f(2,0,-1))/(2*delta)
        u+=(f(3,1,0)+f(3,-1,0)-2*f(3,0,0)+f(5,0,1)+f(5,0,-1)-2*f(5,0,0))/(delta**2)
        u+=(f(4,1,1)+f(4,-1,-1)-f(4,-1,1)-f(4,1,-1))/(4*delta**2)
        err=u/vol
        assert err.is_finite()
        errors.append(float(abs(err).upper()))
    return errors,float(tide),float(scalar)
def run(path,dest,indices=None):
    indices=indices if indices is not None else [7,15,21,25,27,32,35,37]
    with ctx.workprec(310):
        table=[]
        for idx in indices:
            p=Patch(path,idx)
            for angle in ('0','0.61','1.57','3.0'):
                t=real(p.hi);b=arb(angle)
                e1,_,_=check(p,t,b,8)
                e2,m,sc=check(p,t,b,13)
                err,_,_=check(p,t,b,13,True)
                table.append([idx,str(p.hi),angle,*e2,max(e1),max(e2),max(err),m,sc])
                print(idx,angle,'%.3g %.3g %.3g tide %.6f R %.6f'%(max(e1),max(e2),max(err),m,sc),flush=True)
    with Path(dest).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow('piece t beta htt htb hbb phiphi time s Y max_step8 max_step13 wrong radial_tide R4'.split())
        w.writerows(table)
    return table
if __name__=='__main__':run(sys.argv[1],sys.argv[2],list(map(int,sys.argv[3:])) or None)

