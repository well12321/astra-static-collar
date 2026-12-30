"""Directed enclosures in a weighted l1 algebra.
Units of all integer radii are 2^(-bits). A coefficient of parity one
has a common factor i. No use of hardware floating point for bounds.
The same ball identities apply to evaluation of the Jacobians with
a derivative counting only the known background dependence.
"""
import math
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb,ctx,fmpq
from equations import fdseries
if not __debug__:raise RuntimeError('Do not disable assertions')
ctx.prec=192

def real(n):
    if isinstance(n,arb):return n
    if isinstance(n,Q):return arb(fmpq(n.numerator,n.denominator))
    if isinstance(n,float):return real(Q.from_float(n))
    return arb(n)
def positiveceil(x):
    return int(real(x).upper().ceil().unique_fmpz())
def ceildiv(x,y):return (x+y-1)//y
def chop(x,bits):
    # abs_error <1; zero remains zero.
    return (x>>bits) if x>=0 else -((-x)>>bits)
def near(x,y):return (x+y//2)//y
def coefficient(x,scale):
    # Return dyadic center and guaranteed error, both in integer units.
    u=real(x)*scale
    n=int(u.mid().floor().unique_fmpz())
    return n,positiveceil(abs(u-n))

@lru_cache(None)
def weights(K,R,d,two_sided):
    return tuple(positiveceil(real(2**72)*real(R)**abs(k)*(1+real(d)*abs(k))) if two_sided
                 else positiveceil(real(2**72)*(1+real(d)*abs(k))) for k in range(-2*K,2*K+1))
def ratup(z,n=10**14):
    return Q(positiveceil(real(z)*n),n)

class Ball:
    __slots__=('a','r','p','mass')
    # This class represents the slope algebra. Its center is a short
    # real Laurent polynomial times i^p, where p=0 or 1.
    @classmethod
    def configure(cls,K,R,d,bits=130):
        cls.K=K;cls.R=R;cls.d=d;cls.bits=bits;cls.S=1<<bits
        cls.N=2*K+1;cls.zero=(0,)*cls.N
        cls.ww=weights(K,R,d,True);cls.w=cls.ww[K:3*K+1]
        cls.units=None
        cls.rcache={}
    def __init__(self,a,r=0,p=0,mass=None):
        self.a=a;self.p=p
        self.r=r
        if mass is None:
            mass=ceildiv(sum(abs(v)*w for w,v in zip(self.w,a)),1<<72)
        self.mass=mass
    def inflate(self,upper):
        return type(self)(self.a,self.r+positiveceil(real(upper)*self.S),self.p,self.mass)
    def absorb(self,r):
        return type(self)(self.a,self.r+r,self.p,self.mass)
    def norm(self):return self.mass+self.r
    def bound(self):return real(self.norm())/self.S
    def constant_part(self):return self.a[self.K]
    @classmethod
    def const(cls,x):
        if isinstance(x,cls):return x
        cached=isinstance(x,(Q,int))
        if cached and x in cls.rcache:return cls.rcache[x]
        if cached:
            v=Q(x)*cls.S
            n=near(v.numerator,v.denominator)
            r=int(v.denominator!=1)
        else:n,r=coefficient(x,cls.S)
        c=list(cls.zero);c[cls.K]=n
        t=cls(tuple(c),r,0,abs(n))
        if cached:cls.rcache[x]=t
        return t
    def __neg__(self):return type(self)(tuple(-x for x in self.a),self.r,self.p,self.mass)
    def __add__(self,b):
        if not isinstance(b,type(self)):b=self.const(b)
        if not self.mass:return b.absorb(self.r)
        if not b.mass:return self.absorb(b.r)
        assert self.p==b.p,(self.p,b.p)
        return type(self)(tuple(x+y for x,y in zip(self.a,b.a)),self.r+b.r,self.p)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,type(self)):b=self.const(b)
        r=ceildiv(self.norm()*b.r+self.r*b.mass,self.S)
        p=self.p^b.p
        if not self.mass or not b.mass:return type(self)(self.zero,r,p,0)
        N=self.N;K=self.K
        data=[0]*(2*N-1)
        for i,x in enumerate(self.a):
            if x:
                for j,y in enumerate(b.a):
                    if y:data[i+j]+=x*y
        scale=self.S;shift=self.bits
        dropped=sum((abs(data[i])+abs(data[-1-i]))*self.ww[i] for i in range(K))
        rr=0
        val=[]
        neg=self.p and b.p
        for n,w in zip(data[K:K+N],self.w):
            h=near(n,scale);rr+=abs(n-h*scale)*w
            val.append(-h if neg else h)
        return type(self)(tuple(val),r+ceildiv(rr+dropped,scale<<72),p)
    __rmul__=__mul__
    def __pow__(self,n):
        if n==-1:return self.inv()
        if n<0:return (self.inv())**(-n)
        if not n:return self.const(1)
        if n==1:return self
        x=self**(n//2)
        return x*x if not n%2 else (x*x)*self
    def __truediv__(self,b):
        if isinstance(b,int):return self*Q(1,b)
        return self*(self.const(b).inv())
    def inv(self):
        # Defect of any numerical polynomial candidate gives an enclosure.
        assert self.p==0 or not self.mass
        m=Q(self.constant_part(),self.S)
        assert m
        b=self.const(1/m)
        # Products in generating a candidate need no accuracy assumption.
        for _ in range(12):
            b=type(self)(b.a,0,b.p,b.mass)
            t=1-self*b
            if (t.norm()<<50)<self.S or t.mass<=max(20,t.r>>2):break
            b=b*(1+t)
        b=type(self)(b.a,0,b.p,b.mass)
        h=(1-self*b).norm()
        assert h<self.S,('inverse failed',h,self.S)
        return b.absorb(ceildiv(b.mass*h,self.S-h))
    def exp(self):
        assert self.p==0 or not self.mass
        m=Q(self.constant_part(),self.S);z=self-m
        b=self.const(1)
        rem=arb(1);n=0
        while rem>real(Q(1,10**19)) or n<1:
            n+=1
            rem=z.bound()**(n+1)*z.bound().exp()/math.factorial(n+1)
            assert n<150
        for j in range(n,0,-1):b=1+(z*b)*Q(1,j)
        return self.const(real(m).exp())*b.inflate(rem)
    def function(self,key,d):
        # |[t^n]f| <= (2+16n)32^n for n>=1. Horner in (f-f(0))/t.
        assert self.p==0 or not self.mass
        assert self.norm()*128<=self.S
        M=8
        q=self.bound()
        while True:
            lead=real(2+16*(M+1))*32**(M+1)*math.prod(range(M-d+1,M+1))*q**(M-d)
            ratio=32*q*(M+2)/(M+1-d)
            assert ratio<real(Q(1,2))
            if 2*lead<real(Q(1,10**19)):break
            M+=2
            assert M<=72
        h=fdseries(key,d,M)
        y=self.const(h[-1])
        for z in h[-2::-1]:y=self*y+z
        return y.inflate(2*lead)

def square(s):return s*s
def trig_ball(cls,arr,p,tail=0):
    """Input lists are nonnegative frequencies, odd coefficients omit i."""
    K=cls.K;S=cls.S
    assert p==0 or arr[0]==0
    c=[0]*(2*K+1);r=real(tail)*S
    for k,val in enumerate(arr):
        if k<=K:
            x,y=coefficient(val,S)
            c[K+k]=x
            if k:c[K-k]=x*(-1 if p else 1)
        else:y=abs(real(val))*S
        r+=(1+int(k>0))*y*(real(cls.R)**k)*(1+real(cls.d)*k)
    return cls(tuple(c),positiveceil(r),p)

