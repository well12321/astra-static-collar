"""Residual of the polynomial predictor on an angular disk and a radial slab.
Represent nonnegative powers of x=(r-r0)/h and theta/radius. The second
axis in Block holds only nonnegative powers; no reflection factor.
"""
from fractions import Fraction as Q
from pathlib import Path
from flint import arb
from algebra import real,positiveceil,coefficient,ratup
from defect import Block
import hodograph as h
from fold_bounds import Part,scale,sqrt_ball
import sys,math,json
if not __debug__:raise RuntimeError('Assertions required.')

def input_block(pol,part,dt=0,dth=0):
    K=Block.K
    assert part.L<=Block.D and part.K<=K
    scale_ratio=Block.R/scale
    rows=[]
    err=arb(0)
    for i,row in enumerate(pol):
        if i<dt:continue
        a=[0]*(2*K+1)
        for j,x in enumerate(row):
            if not x or j<dth:continue
            y=Q.from_float(float(x))
            if dt:y*=Q(i)/part.h
            if dth:y*=Q(j)/scale
            k=j-dth
            z=real(y*scale_ratio**k)
            v,r=coefficient(z,Block.S)
            a[K+k]=v
            err+=real(r)*real(1+Block.d*k)
        rows.append(a)
    return Block(rows,positiveceil(err))
def residual(p,R,delta,extra=4,bits=114):
    m=max(1,int(R/delta))
    gain=max(Q(1),Q(m)*delta/R)
    Block.configure(p.K+extra,R,Q(1,m),bits,p.L+extra)
    x=[input_block(a,p) for a in p.raw]
    z=[input_block(a,p,dth=1) for a in p.raw]
    dx=[input_block(a,p,dt=1) for a in p.raw]
    q=dx[6:11];q[3]=dx[0]
    f=h.use(Block,x,z,q,sqrt_ball(x[5]),h.Hfull,h.Htape)
    y=f[:5]+[v-w for v,w in zip(dx,f[5:])]
    return [ratup(v.bound()*real(gain),10**29) for v in y]
def endpoint(part,side):
    x=real(side)
    return [[p(x) for p in polys] for polys in part.polys]
def jumps(a,b,R,d):
    # a,b are arrays of coefficients of (theta/scale)^j, including parity zeros.
    return [ratup(sum(abs(u-v)*real(R/scale)**j*(1+real(d/R)*j)
                      for j,(u,v) in enumerate(zip(x,y))),10**31)
                 for x,y in zip(a,b)]
def initial_cost(seed,part,R,d,center=Q(0)):
    from fold_guess import initial
    vals,modes=initial(seed,part.K,center)
    K=part.K
    poly=[[u[k] for k in range(K+1)] for u in vals]
    errors=jumps(poly,endpoint(part,0),R,d)
    def trigtail(k):
        # Tail of exp(k R) with the extra factor 1 + d * j / R.
        a=real(R)*k
        val=real(1);total=real(1)
        for j in range(1,K+1):
            val*=a/j
            total+=val*(1+real(d/R)*j)
        return abs(a.exp()*(1+real(d)*k)-total)
    n=max(x[-1] for x in modes)
    tails=[trigtail(k) for k in range(n+1)]
    for i,(u,v,n) in enumerate(modes):
        for slot,pol,order in [(i+1,u,0),(i+6,v,0),(i+11,u,1)]:
            err=sum(2*k**order*abs(pol[n+k])*tails[k] for k in range(1,n+1))
            errors[slot]+=ratup(err,10**31)
    # log(1+c*cos(theta)), t and theta derivatives have modulus <1
    # on |theta|<=1 for these data. Use Cauchy's inequalities.
    from model import ir
    assert real(ir)*(-real(seed.hi)).exp()*real(1).exp()<real(Q(1,4)) and R<1
    cut=R**(K+1)*(1/(1-R)+d/R*((K+1)/(1-R)+R/(1-R)**2))
    for k in (3,8,13):errors[k]+=cut
    return errors
if __name__=='__main__':
    from patch import Patch
    p=Part(sys.argv[1],0)
    print('initial',list(map(float,initial_cost(Patch('fhi',37),p,Q('.142'),Q('.01')))))
    e=residual(p,Q('.142'),Q('.01'))
    print('defect',list(map(float,e)))

