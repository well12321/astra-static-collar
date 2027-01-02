"""Independent checks of the subleading packet coefficients.
Differential identities are symbolic. Integrals not in packet_bounds.py
are numerical cross-checks of analytic formulae in the paper.
"""
from pathlib import Path
import sys,json,csv
from math import pi,sin,cos,atan,sqrt
from scipy.integrate import quad
import sympy as sp
from prepared import stress,prep
from transport import write

def coeff():
    x,m,Z,k,b,h,t,u,D,eta,z,a,c=sp.symbols('x m Z k b h t u D eta z a c')
    P=sp.pi
    gamma=1/P
    ok={}
    def check(name,expr):
        assert sp.simplify(expr)==0,name
        ok[name]=True
    v=1/(1+x*x)
    U=gamma*x*sp.atan(x)-m*x/2
    W=gamma*(x-sp.atan(x))
    check('u1',sp.diff(U,x,2)/4-gamma*v**2/2)
    check('w1',sp.diff(W,x,2)/4-gamma*x*v**2/2)
    check('projection',U+x*W-(gamma*x*x-m*x/2))
    J=2*(gamma*P/8-m/4-4*(gamma*P/16-m/8))
    check('first_integral',J-m/2+sp.Rational(1,4))
    K0=2/(3*P);b0=4/(3*P)
    B1=(gamma*J+b0/2+K0*(m-1)/2-Z/2-b0*m)/2
    B=-(m-1)/4+h*B1
    A=1-h/P
    check('Bu',B1-(1-6*m)/(24*P)+Z/4)
    check('phase',sp.diff(-4*A*B,h).subs(h,0)-5/(6*P)-Z)
    check('scale',sp.diff(A**4/(1+K0*h),h).subs(h,0)+14/(3*P))
    check('memory',2*b0-K0-2/P)
    k=2*P/(P+h)
    kap=2/(P*(k*k-1))
    coef=(P+h)/(6*kap*k*k)
    check('cost',coef.subs(h,0)-P*P/16)
    check('cost_prime',sp.diff(coef,h).subs(h,0)-P/48)
    check('state_projection',2*sp.integrate(sp.cos(x/2)**2*sp.sin(4*x),(x,0,P))-sp.Rational(8,15))
    check('q_initial',(((-D/(2*A**2))**2/2-z/2)/((D**2/4-A**4*z)/A**2))-1/(2*A**2))
    return ok
def main(out):
    symbolic=coeff()
    (out/'packet_identities.json').write_text(json.dumps(symbolic,indent=2)+'\n',encoding='utf8')
    rows=[]
    for h in (.1,.05,.025,.0125,.00625,.003125,.0015625):
        for a in (-.15,.08,.15):
            k,kap,b,cost,Q=prep(h,a*h)
            f=lambda s:stress(s+h/2,2*k,b,kap)
            val=2*quad(f,-h,pi,epsabs=2e-15)[0]
            assert abs(val-cost)<1e-13
            th=(cost/(a*h)**2-pi*pi/16)/h
            rows.append(dict(h=h,a=a,E_numeric=val,E_exact=cost,error=abs(val-cost),slope=th,limit=pi/48))
    write(out/'preparation_energy.csv',rows)
    print('identities',len(symbolic),'cost quadrature',max(t['error'] for t in rows))
    ints=[]
    for m in (1.2,2.,4.,6.):
        def I(x):
            v=1/(1+x*x)
            return 2*((x*atan(x)/pi-m*x/2)*v*v-4*(x*x/pi-m*x/2)*v**3)
        q=quad(I,0.,float('inf'),epsabs=1.e-13,epsrel=1.e-13)[0]
        assert abs(q-m/2+.25)<2e-13
        ints.append(dict(m=m,quadrature=q,exact=m/2-.25))
    write(out/'front_integral.csv',ints)
if __name__=='__main__':main(Path(sys.argv[1]))
