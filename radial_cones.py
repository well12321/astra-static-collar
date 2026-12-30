"""Characteristic roots near the first fold along the exterior meridian.
A real Lorentz frequency is obtained by an imaginary Euclidean frequency.
This check uses the second order auxiliary-frame symbol on the quotient
away from the auxiliary null cone. No assertion of full hyperbolicity.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys,json,csv
if not __debug__:raise RuntimeError("Use assertions.")
from flint import arb,arb_mat
from algebra import Ball,real
from fold_tip import state,second,bound
from fold_bounds import Part,sqrt_ball
from tip_extension import ar
from atlas import read_atlas
from depth import show_pair,cover
from model import a,metadata
from symbol import coeffs
import hodograph as hod
def determinant(data):
    X,Z,ZZ,dr=data
    Ball.configure(0,Q(1),Q(0),156)
    x,z=list(map(Ball.const,X)),list(map(Ball.const,Z))
    values=hod.use(Ball,x,z,[Ball.const(0)]*5,sqrt_ball(x[5]),hod.linear,hod.constant_tape)
    m=arb_mat(5,5,[ar(v) for v in values[5:]])
    return m.det()
def check(data,at_tip):
    X,Z,ZZ,dr=data
    u,n,p,s,Y=X[1:6]
    ut,nt,pt,st,yt=X[6:11]
    ubb,nbb,pbb,sbb,ybb=Z[11:16]
    c=(-u).exp(); c2=c*c
    v=c*st;w=c*yt;M=v*v
    A,As,B1,B2,B3,B1s,B1ss,B2s,L,I,J,JM,JMM,LM,Qs,QM,QMs,QMM,PM,PMM=coeffs(s,M,Y,w*w)
    F=1+real(a)*s+s*s/2;C=real(a)+s
    k=B1+2*M*B2
    chi=A-2*B1*M
    assert chi.overlaps(A*L*L) and L>1 and I>0 and chi>0
    h1=c2*(sbb+ut*st);h2=c2*pt*st;h3=c2*nt*st
    hs=h1+h2+h3
    d0=-C*(L+2*M*LM)/2
    d01=d0+k*(h2+h3);d02=d0+k*(h1+h3);d03=d0+k*(h1+h2)
    a0=2*LM*v*w;a3=J*v*w
    f0=d01-d02
    f3=B1*(h2-h1)
    l2=L*L
    assert not (a0-l2*a3).contains(0)
    # This nonnegative square term is strictly positive.
    mix=2/A*(f0-l2*f3)**2+(a0-l2*a3)**2/I
    assert mix>0 and M>0 and Y>0
    # S_radial / T_r using the determinant of the reduced implicit system.
    det=determinant(data)
    coef=F**3*(1+3*C*C/(2*F))*det/(real(hod.alpha)*chi**3*L)
    assert coef>0
    # Quantities proportional to T_r, e.g. hn=T_r*h0. At tip set T_r=0.
    nu=real(0) if at_tip else dr[0]
    if not at_tip:assert nu>0
    hn=c2*(-real(hod.alpha)-ut*st*nu)
    curvature=-c2*(dr[6]+ubb*nu+dr[8]+(pt*pt-ut*pt)*nu)
    K12=-c2*(pbb+ut*pt)
    x3=(-2*PM+JM*M*w*w)*nu
    z3=2*(Qs-M*QMs)*nu-4*M*QMM*hn-4*QM*(hn+nu*(h1+h2))
    q3=-2*k*curvature-2*B1*K12*nu+(-6*B1s+4*M*B2s)*(hn+nu*(h1+h2))
    q3+=8*M*B3*hn*(h1+h2)-2*M*B1ss*nu-8*M*B2s*hn+12*B2*(hn*(h1+h2)+h1*h2*nu)
    g31=k*hn+nu*(-As/2+B1s*M+B1*h2);g32=k*hn+nu*(-As/2+B1s*M+B1*h1)
    P3n=x3+z3+q3-2*A*nu*d03**2/chi**2+4*d03*(g31+g32)/chi
    assert P3n>0
    if at_tip:
        t2=second(data)
        assert t2<0
        D=(-2*t2*c*L).sqrt()
        slow=(coef/P3n).sqrt()/L*D
        fast=mix/(2*l2*l2*P3n)*D
        assert slow>0 and fast>0
        return dict(detGq=det,S0_over_nu=coef,nu_P3=P3n,mix=mix,aux_to_phys_L=L,
                    nu_over_sqrt_distance=D,slow_coefficient=slow,fast_excess_coefficient=fast)
    # Independent calculation of p0 for finite positive nu, compare determinants.
    Rt=2*c2*(-pbb-ut*pt-nbb-ut*nt-pt*nt)
    x0=-2*PM-4*M*PMM+w*w*(J+5*M*JM+2*M*M*JMM)
    z0=2*(Qs+M*QMs)-4*(QM+M*QMM)*hs
    q0=-k*Rt-(6*B1s+4*M*B2s)*hs+(6*B2+4*M*B3)*(hs*hs-h1*h1-h2*h2-h3*h3)
    P0=x0+z0+q0-2*d03**2/chi+4*d03*(d01+d02)/chi
    S=P0-2*f0*f0/chi-a0*a0/L
    assert S.overlaps(nu*coef),(S,nu*coef)
    assert S>0
    # Multiply the quadratic characteristic equation by nu and use y=L^2+z.
    # A2*z^2 - A1*z - nu*mix = 0. Avoid cancellation in the positive root.
    A2=P3n-nu*(2*f3*f3/A+a3*a3/I)
    A1=nu*P0-l2*P3n-nu*(4*(f0-l2*f3)*f3/A+2*(a0-l2*a3)*a3/I)
    assert A2>0 and A1<0
    positive=2*nu*mix/((A1*A1+4*A2*nu*mix).sqrt()-A1)
    # y_slow*y_fast = L^2*S0*nu/A2. S0=nu*coef on shell.
    slow=(l2*nu*nu*coef/(A2*(l2+positive))).sqrt()/L
    fast=positive/l2/((1+positive/l2).sqrt()+1)
    assert slow>0 and slow*L<1 and fast>0
    return dict(T=X[0],nu=nu,detGq=det,S0=nu*coef,independent_S0=S,L=L,
                slow_over_c=slow,fast_excess_over_c=fast)
def run(predict,folder):
    path=Path(predict);folder=Path(folder)
    root=read_atlas(folder/'limit.json')
    assert all(root[k]==v for k,v in metadata().items())
    d=read_atlas(folder/'dynamics.json')
    assert len(d)==48
    def values(a,b):
        rec=next(z for z in d if z['a']<=a<=b<=z['b'])
        part=Part(path,rec['i'])
        return state(part,rec,(a-part.lo)/part.h,(b-part.lo)/part.h)
    tip=values(*root['r'])
    assert tip[3][0].contains(0)
    enc=lambda dd:{k:show_pair(v) for k,v in dd.items()}
    r=enc(check(tip,True))
    print('tip',r,flush=True)
    finite={}
    for z in [Q(0),Q(1,4),Q(1,2),Q(3,4),Q(7,8),Q(9,10)]:
        assert z<root['r'][0]
        row=enc(check(values(z,z),False))
        finite[str(z)]=row
        print('r',z,row['slow_over_c'],row['fast_excess_over_c'],flush=True)
    result=dict(**metadata(),tip=r,finite=finite)
    (folder/'radial_cones.json').write_text(json.dumps(result,indent=1),encoding='utf8')
    return result
if __name__=='__main__':run(*sys.argv[1:3])

