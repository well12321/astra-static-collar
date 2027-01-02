"""Interlacing certificate for the odd unit-impulse response.
All transcendental operations and residue enclosures use Arb balls. The
clock coefficient at the double pole uses an exact algebraic tuning rule.
Intervals are local to the stated linear model, not experimental errors.
"""
from pathlib import Path
from fractions import Fraction
from flint import arb,ctx
import csv,json,sys
from transport import write

def num(z):return float(z.mid())
def ball(q):return arb(q.numerator)/q.denominator
def certificate(out,wmax=80):
    ctx.dps=66
    pi=arb.pi()
    ratios=(Fraction(1,4),Fraction(25,8))
    r=[pi*ball(x) for x in ratios]
    kq=[2/(1+x) for x in ratios]
    k=[ball(a) for a in kq]
    d=[a*a-1 for a in k]
    L=[pi+x for x in r]
    F=[4+3*u-pi*u*(x/2).tan() for x,u in zip(r,d)]
    w=F[0]/(F[0]-F[1])
    S=(1-w)*d[0]+w*d[1]
    kap=[2*z/(pi*S) for z in (1-w,w)]
    assert S>0 and F[0]>0 and F[1]<0 and w>0 and w<1
    assert ((1-w)*F[0]+w*F[1]).contains(0)
    def cubic(r,d):
        t=(r/2).tan()
        return pi+pi**2*t-d*(pi**3/12+pi**2*r*(1+t*t)/4+pi**3*t*t/4)
    c3=1+sum(b*cubic(y,v) for b,y,v in zip(kap,r,d))
    mass=8/c3
    B=sum(4*v*j*j/l for v,j,l in zip(kap,k,L))
    nu0=1/B
    assert c3>0 and mass>0 and nu0>0
    def G(y,deriv=False):
        # G = (1-y^2)^2 K(-y^2) / y for positive y away from poles.
        cc=(pi*y/2).cos();ss=(pi*y/2).sin()
        value=(y*y-1)*y
        der=3*y*y-1
        for z,j,l,v in zip(r,k,L,kap):
            cl=(z*y/2).cos();sl=(z*y/2).sin()
            den=(l*y/2).sin()
            h=cc*cl/den
            value+=2*v*(j*j-y*y)*h
            if deriv:
                dh=-(pi*ss*cl+z*cc*sl+l*h*(l*y/2).cos())/(2*den)
                der+=2*v*((j*j-y*y)*dh-2*y*h)
        return der if deriv else value
    poles=sorted(set(q*n for q in kq for n in range(2,int(wmax/q)+1)))
    assert all(q.denominator!=1 or q.numerator%2==0 for q in poles)
    modes=[(arb(0),nu0)]
    rows=[dict(omega='0',weight=nu0.str(22),left='zero',right='zero')]
    for x0,x1 in zip(poles[:-1],poles[1:]):
        if x0<1<x1:
            y=arb(1);m=mass
        else:
            l=ball(x0);b=ball(x1)
            for _ in range(90):
                c=(l+b)/2
                g=G(c)
                if g>0:b=c
                elif g<0:l=c
                else:raise ArithmeticError(('root not isolated',x0,x1,c,g))
            assert G(l)<0 and G(b)>0
            y=l.union(b)
            gy=G(y,True)
            assert gy>0
            m=2*(1-y*y)**2/(y*y*gy)
            assert m>0
        modes.append((y,m))
        rows.append(dict(omega=y.str(23),weight=m.str(22),left=str(x0),right=str(x1)))
    left=1-sum(m for y,m in modes)
    threshold=ball(poles[-1])
    assert left>0 and left<arb('0.05')
    errE=left*(threshold**2+1)/(threshold**2-1)
    errT=left*(2*threshold/(threshold**2-1)+pi/2)/(threshold**2-1)
    # Absolute bound for the part away from the tuned atom, including all t>=pi.
    restE=nu0+errE
    restT=nu0*pi/2+errT
    for y,m in modes[1:]:
        if y==1: continue
        u=y*y
        restE+=m*(u+1)/abs(u-1)
        restT+=m*(2*y*abs((pi*y/2).cos())/abs(u-1)+pi/2)/abs(u-1)
    # Compare a direct solution at t=(2*j+1/2)*pi against the frequency sum.
    with (out/'resonance_traces.csv').open(encoding='utf8') as f:
        trace=[x for x in csv.DictReader(f) if x['case']=='odd']
    verify=[]
    for j in (1,5,20,40,80,160,240,300,319):
        t=pi*(4*j+1)/2
        E=-t*mass/2;T=mass*pi*(t-pi/2)/4
        for y,m in modes[1:]:
            if y==1:continue
            E+=m*y*y*(y*t).cos()/(y*y-1)
            T-=2*m*y*(pi*y/2).cos()*(y*(t-pi/2)).sin()/(y*y-1)**2
        point=trace[32*j+8]
        e=float(point['E']);v=float(point['T'])
        assert abs(float(point['t'])-num(t))<2.e-12
        de=abs(e-num(E));dt=abs(v-num(T))
        verify.append(dict(period=j,t=num(t),E_series=num(E),E_direct=e,
                   T_series=num(T),T_direct=v,E_diff=de,T_diff=dt,
                   E_tail_bound=num(errE.upper()),T_tail_bound=num(errT.upper()),
                   E_enclosure=(E+arb(0,errE)).str(18),T_enclosure=(T+arb(0,errT)).str(18)))
    assert all(rec['E_diff']<rec['E_tail_bound'] and rec['T_diff']<rec['T_tail_bound']
               for rec in verify)
    # Higher accuracy at low frequency from the untruncated closed form.
    info=dict(long_weight=w,S=S,cubic=c3,nu_one=mass,nu_zero=nu0,
              slope_energy=-mass/2,slope_time=pi*mass/4,
              upper_frequency=threshold,residual_mass=left,tail_E=errE,
              tail_T=errT,remainder_E=restE,remainder_T=restT)
    info={key:value.str(22) for key,value in info.items()}
    info.update(terms=len(modes),count_distinct_poles=len(poles))
    return rows,verify,info

if __name__=='__main__':
    path=Path(sys.argv[1])
    rows,vs,info=certificate(path)
    write(path/'spectrum.csv',rows)
    write(path/'spectral_comparison.csv',vs)
    (path/'certificate.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    print(info)
    print('max difference',max(r['E_diff'] for r in vs),max(r['T_diff'] for r in vs))
