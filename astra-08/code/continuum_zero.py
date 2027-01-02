"""Continuous return laws vanishing at a resonant frequency.

Positive path mixtures are tuned by a real integral. A separate contour
evaluation uses the original exponential delay operator at Re(s)>0.
Intervals enclose the reported transforms, not complete time histories.
"""
from pathlib import Path
import sys, json
from flint import acb, arb, ctx

ctx.dps=68
pi=arb.pi()
width=arb(1)/32
share=arb(1)/20
centers=[pi/4,25*pi/8]
half=pi/200

def quad(fun):
    val=acb.integral(fun,0,1,rel_tol=arb('1e-54'),abs_tol=arb('1e-54'),
                     eval_limit=120000,depth_limit=120)
    if not val.is_finite() or val.rad()>arb('1e-46'):
        raise ArithmeticError('quadrature insufficient: '+str(val))
    return val

def real(val):
    assert 0 in val.imag and val.real.is_finite()
    return val.real

def parts(two_alpha,mode,s=None):
    # Regular intervals are uniform in r. On the middle component,
    # u=(4 pi/(pi+r))^2=1 +/- width*x^2. The measure on each half is
    # (1+alpha)*x^(2*alpha+1) dx. The transformed products remove real poles.
    def integrand(x,analytic,component):
        if component<2:
            r=centers[component]+half*(2*x-1)
            k2=(2*pi/(pi+r))**2
            jac=acb(1)
            if mode in ('phi','cubic'):
                jtan=(r/2).tan()
                if mode=='cubic':jtan2=jtan**2
        else:
            z=width*(1 if component==2 else -1)
            v=1+z*x*x
            root=v.sqrt(analytic=analytic)
            r=4*pi/root-pi
            k2=v/4
            power=two_alpha+1
            c=1+arb(two_alpha)/2
            jac=c*x**power
            if mode in ('phi','cubic'):
                delta=-4*pi*z/(root*(1+root))
                # r-3*pi=x^2 delta. sinc is sin(t)/t without pi.
                d=delta*x*x/2
                scaled=-2*d.cos()/(delta*d.sinc())
                jtan=c*x**(power-2)*scaled
                if mode=='cubic':
                    assert power>=4
                    jtan2=c*x**(power-4)*scaled**2
        D=k2-1
        if mode=='D':return jac*D
        if mode=='phi':return jac*(4+3*D)-pi*D*jtan
        if mode=='cubic':
            return (jac*(pi-D*(pi**3/12+pi*pi*r/4))+pi*pi*jtan
                    -D*pi*pi*(r+pi)*jtan2/4)
        if mode=='direct':
            H=(1+(-pi*s).exp())*(1+(-r*s).exp())/(1-(-(pi+r)*s).exp())
            return jac*(s*s+k2)*H
        raise ValueError(mode)
    out=[quad(lambda x,analytic:integrand(x,analytic,j)) for j in range(4)]
    return out[:2]+[out[2]+out[3]]

def fmt(v):
    if not v.is_finite() or v.rad()>=arb('2e-13'):
        raise ArithmeticError('interval too wide '+str(v))
    return v.str(18)

def peak_certificate(avg,S,c0,coeff):
    """A bound for the entire linear response at quarter-phase samples.
    Exact algebraic constants below are upper/lower bounds established in
    the appendix. All arithmetic here uses Arb real/complex balls.
    """
    eps=width
    x=acb(-1,eps);s=x.sqrt()
    N=s*(x+1)+2*avg(parts(1,'direct',s))/(pi*S)
    B=-(s*N/(x+1)**2).imag/eps
    assert B>36 and B<37
    b=arb(1)/160
    assert b*(2+b)<width/2
    def multiplier_bounds(r,c):
        low=(1-r).sqrt();high=(1+r).sqrt()
        u=(1-low)*pi/2
        sinc_low=1-u*u/6
        v_min=4*c*low**5/(1+high)**2*sinc_low**2
        v_max=4*c*high**5/(1+low)**2
        der=v_max*(arb(5)/(2*(1-r))+1/(low*(1+low))+
                        2*(u/3)/sinc_low*pi/(4*low))
        return v_min,v_max,der
    m_min,m_max,m_der=multiplier_bounds(width,c0)
    assert m_min>2 and m_max<arb(5)/2 and m_der<8
    # Subtracted local integral, the remaining part and the Cauchy tail.
    real_error=(4*B+32*width.sqrt()+15/width.sqrt()
                 +8*pi*(width/2).sqrt())
    assert real_error<243
    pref=2/(2-b)**(arb(5)/2)
    pref_der=pref*(pi/2*(pi*b/2)/3+arb(5)/(2*(2-b)))
    assert pref<arb('0.37') and pref_der<1
    lipschitz=2*(pref*(real_error+8*pi*(width/2).sqrt())*(2+b).sqrt()/
                 (4*pi*pi)+pref_der*b.sqrt()/(2*pi))
    assert lipschitz<10
    peak=coeff*pi/2
    exact=1/(2*pi.sqrt()*c0)
    assert peak.overlaps(exact)
    samples=[]
    for j in (20,26,32,42):
        n=2**j;tau=2*pi*n
        main=peak*tau.sqrt()
        err=pi/(4*b)+2*peak/(2*pi*b).sqrt()+10*(1+(tau*b).log())
        assert tau*b>1 and main>err
        samples.append(dict(n=n,main=fmt(main),radius=fmt(err),lower=fmt(main-err),
                            upper=fmt(main+err),relative=fmt(err/main)))
    return dict(B_at_width=fmt(B),multiplier_limits=[fmt(v) for v in (m_min,m_max,m_der)],
                real_bound=fmt(real_error),lip_bound=fmt(lipschitz),peaks=samples)

def run(two_alpha):
    alpha=arb(two_alpha)/2
    A=[real(u) for u in parts(two_alpha,'phi')]
    D=[real(u) for u in parts(two_alpha,'D')]
    w=((1-share)*A[0]+share*A[2])/(A[0]-A[1])
    weights=[1-share-w,w,share]
    def avg(v):return sum(x*y for x,y in zip(weights,v))
    S=avg(D)
    assert min(weights)>0 and S>0 and 0 in avg(A)
    c0=3*share*(alpha+1)/(32*S*width**(alpha+1))
    row=dict(alpha=fmt(alpha),short=fmt(weights[0]),long=fmt(w),S=fmt(S),
             density=fmt(c0),phi_means=[fmt(v) for v in A])
    if two_alpha==1:
        coeff=(pi*alpha/2).cos()/(arb(2)**alpha*pi*c0*(1+alpha).gamma())
    elif two_alpha==2:
        coeff=1/(4*c0)
    else:
        cubic=avg([real(v) for v in parts(two_alpha,'cubic')])
        I=(1+2*cubic/(pi*S))/8
        row['I']=fmt(I);row['M']=fmt(1/I)
        assert I>1
        coeff=1/(2*I)
    row["energy_coefficient"]=fmt(coeff)
    row["time_coefficient"]=fmt(coeff*pi/2)
    checks=[]
    for digits in (3,6,9,12):
        eps=arb(10)**(-digits)
        x=acb(-1,eps);s=x.sqrt()
        assert s.real>0
        # Independent small complex-frequency check. No Hilbert-transform
        # expansion, spectral reconstruction or time exponent enters N.
        N=s*(x+1)+2*avg(parts(two_alpha,'direct',s))/(pi*S)
        K=s*N/(x+1)**2
        E=(x+1)/N
        T=(1+(-pi*s).exp())/(s*N)
        B=-K.imag/eps
        assert B>0 and (T/E).real<0
        record=dict(eps=fmt(eps),B=fmt(B),T_over_E_real=fmt((T/E).real),
                    T_over_E_imag=fmt((T/E).imag),K_real=fmt(K.real))
        if two_alpha==1:
            test=B*eps**(1-alpha)*(pi*alpha/2).cos()/(pi*c0)
            record['response_coefficient']=fmt(abs(E)*eps**(1+alpha)/(arb(2)**alpha*(1+alpha).gamma()))
        elif two_alpha==2:
            test=None if not checks else (B-prev)/(2*c0*(prev_eps/eps).log())
        else:
            test=B/I
        record['ratio']=fmt(test) if test is not None else None
        prev=B;prev_eps=eps
        checks.append(record)
    assert abs(test-1)<arb('2e-4')
    row['vertical_checks']=checks
    if two_alpha==1:row['finite_time']=peak_certificate(avg,S,c0,coeff)
    print('alpha',row['alpha'],'S',row['S'],'w',row['long'],'energy',row["energy_coefficient"],
          'time',row['time_coefficient'],'ratios',[a['ratio'] for a in checks],flush=True)
    return row

if __name__=='__main__':
    result=[run(a) for a in (1,2,4)]
    (Path(sys.argv[1])/'continuum_zero.json').write_text(
        json.dumps(result,indent=2)+'\n',encoding='utf8')
