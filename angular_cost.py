"""Compare the length of all inward normal geodesics with the exterior
meridian. Bounds on log(e^u/L) are integrated, even when locally negative.
Use symmetry on beta=0,pi and the Jacobian enclosure from panorama.
"""
import sys,json,csv
from pathlib import Path
from fractions import Fraction as Q
import panorama as p
from flint import arb
from depth import Analysis,real,upper,lower,tail,angular,cosvalue,cover,show,show_pair
from model import a,eta,metadata
from atlas import DELTA,read_atlas
if not __debug__:raise RuntimeError('Assertions required')
def h(x):
    assert x.is_finite()
    return abs(x).upper()
def early(path,regular,J,div=16):
    f=Path(regular)
    d=Analysis(path,f/'atlas.json',f/'energy.csv')
    info=read_atlas(f/'atlas.json')
    rho=info['terminal'];delt=info['delta']
    assert rho>0 and delt>0
    assert d.end==p.entry_time()
    rows=[]
    gain=arb(0)
    for seg,eps in zip(d.segs,d.E):
        for i in range(div):
            l=Q(i,div);r=Q(i+1,div)
            lo,hi=seg.trange(l,r);x=cover(l,r)
            val=lambda k:[q(x) for q in seg.polys[k]]
            u,s,st=map(val,('u','s','st'))
            vel=real(eps*hi**3)
            zero=real(eps*hi**4/3)
            bb=vel/real(delt)
            # The true u(beta)-u(0) is at least k_u*(1-cos beta).
            ku=-2*u[1]-2*tail(u,2,2)-bb
            du=2*tail(u,2)+bb
            ds=2*tail(s,2)+bb
            dst=2*tail(st,2)+bb/real(rho)
            u0=u[0]-cover(lo,hi)
            umin=u0.lower()-2*tail(u)-zero
            umax=u0.upper()+2*tail(u)+zero
            sv=h(angular(s))+zero
            fv=real(1-a*a/2)
            st_max=h(angular(st))+vel
            sb_max=2*tail(s,1)+vel
            q=st_max*st_max+sb_max*sb_max
            # sin^2 <= 2(1-cos). The s_beta^2 contribution is quadratic.
            diff=2*st_max*dst+2*ds*ds
            g=real(eta/4)*(-4*umin).exp()/fv
            assert g*q*q<real('.001')
            cost=g*(2*q*diff+q*q*(4*du+(real(abs(a))+sv)*ds/fv))
            # |d(log L)/dT| < 3 in this domain.
            c=(ku-3*cost).lower()
            # e^u/L >= e^u / 1.01 for T <= .001 on the small branch
            if c>=0:term=c*umin.exp()/real('1.01')*(1-J)*(1-J)
            else:term=c*umax.exp()*(1+J)*(1+J)
            gain+=term*real(hi-lo)
            rows.append([seg.index,str(lo),str(hi),show(lower(ku)),show(upper(cost)),show(lower(term)),show(lower(gain))])
    print('early length coefficient',gain,flush=True)
    return gain,rows
def late(data,epsRat,l):
    X,Z,ZZ,dr,dtheta=data
    # Evaluate |beta|-scaled odd derivatives. For the centered disk
    # the mean value theorem applies on its full symmetric interval.
    def odd(i):
        if not l:return h(Z[i])
        return h(X[i])/real(l)
    def oddz(i):
        if not l:return h(ZZ[i])
        return h(Z[i])/real(l)
    du=odd(11);ds=odd(14)
    w=oddz(0)
    v=h(X[9]);b=h(X[14])
    dst=oddz(9)+real(p.alpha)*w*epsRat
    sbb=h(Z[14])+h(Z[0])*(h(Z[9])+real(p.alpha)*h(Z[0])*epsRat)
    q=v*v+b*b
    diff=2*v*dst+2*ds*sbb
    g=real(eta/4)*(-4*X[1]).exp()/real(1-a*a/2)
    assert g*q*q<real('.001')
    dT=g*(2*q*diff+q*q*(4*du+(real(abs(a))+h(X[4]))*ds/real(1-a*a/2)))
    # sup of e |d_beta (exp(u)/L)| / |beta|
    return (X[1].exp()*(du+3*dT)).upper()
def combine(gain,sup,J):
    # beta(t)^2<=pi^2/2*(1-cos beta(t)), and int dt/e<=2 D0.
    deduction=real(2*p.D0)*sup*arb.pi()**2/4*(1+J)**2
    print('late derivative bound',sup,'late deduction',deduction,'gap',gain-deduction,flush=True)
    assert gain>deduction
    return deduction,gain-deduction

