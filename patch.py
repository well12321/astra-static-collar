"""Read dyadic predictors and enclose their values on subintervals."""
from pathlib import Path
import math
import numpy as np
from fractions import Fraction as Q
from functools import lru_cache
from flint import arb,arb_poly,ctx
from algebra import real,positiveceil,ceildiv,Ball,trig_ball
from equations import fields,suffixes
from model import ir,ell
if not __debug__:raise RuntimeError('Keep assertions enabled.')
class Patch:
    def __init__(self,path,i):
        self.index=i
        with np.load(Path(path)/('seg%02d.npz'%i),allow_pickle=False) as f:
            a,b,c,d=map(int,f['ends'])
            xs=f['xs'];ws=f['sq']
        self.lo=Q(a,b);self.h=Q(c,d)-self.lo
        assert self.h>0 and self.lo>=0
        self.hi=self.lo+self.h
        self.K=K=ws.shape[-1]//2
        assert xs.shape[2]==ws.shape[1]==2*K+1
        self.data={}
        for name,x in zip(('u','n','p','s','w'),(*xs[:4],ws)):
            assert np.isfinite(x).all()
            # Average the two signs as an exact rational number.
            vals=[[Q((Q.from_float(float(row[K+k]))+Q.from_float(float(row[K-k])))/2) for row in x] for k in range(K+1)]
            if not self.lo:
                assert all(all(not z for z in row[:(2 if name=='w' else 8)]) for row in vals)
                if name=='w':
                    assert all(not row[2] for row in vals[1:])
                    vals[0][2]=self.h*self.h
            self.data[name]=vals
        self.polys={}
        for name,vals in self.data.items():
            p=[arb_poly(list(map(real,row))) for row in vals]
            self.polys[name]=p
            self.polys[name+'t']=[s.derivative()*real(1/self.h) for s in p]
            self.polys[name+'tt']=[s.derivative()*real(1/self.h) for s in self.polys[name+'t']]
            if name=='w' and not self.lo:
                self.polys['w0']=[arb_poly(list(map(real,row[2:])))*real(1/self.h**2) for row in vals]
    def trange(self,left=Q(0),right=Q(1)):
        assert 0<=left<=right<=1
        return self.lo+left*self.h,self.lo+right*self.h
    def unscaled(self,cls,left=Q(0),right=Q(1),at_end=False):
        # A time interval and Fourier coefficients in the true time variable.
        tau=real(left).union(real(right))
        a,b=self.trange(left,right)
        t=real(a).union(real(b))
        p={}
        for name in ('u','n','p','s','w'):
            for der in ('','t','tt'):
                c=[v(tau) for v in self.polys[name+der]]
                for j in range(3-len(der)):
                    p[name+der+'b'*j]=trig_ball(cls,[val if j==0 else k*val if j==1 else -k*k*val for k,val in enumerate(c)],int(j==1))
        if at_end:return p
        if not self.lo:
            p['w0']=trig_ball(cls,[v(tau) for v in self.polys['w0']],0)
        else:
            p['w0']=p['w']*cls.const(1/t**2)
        return p
def square_jet(p):
    w=p['w']
    r={'y':w*w}
    for a in ('t','b'):r['y'+a]=2*w*p['w'+a]
    for a,b in ('tt','tb','bb'):r['y'+a+b]=2*(w*p['w'+a+b]+p['w'+a]*p['w'+b])
    return r
def bg_values(t,n):
    # Coefficients of derivatives of log(1+c cos beta).
    c=(-real(t)).exp()*real(ir)
    assert abs(c)<real(Q(1,2))
    u=1/(1-c*c).sqrt()
    r=-c/(1+(1-c*c).sqrt())
    ans=[[] for _ in range(5)]
    for k in range(n+1):
        x=r**k if k else real(1)
        for a,z in zip(ans,(u*x-int(k==0),-x if k else arb(0),(-c*c*u**3-k*u*u)*x,k*u*x,k*x)):
            a.append(z)
    return ans,abs(r)
def bg_tail(n,ratio,d):
    # Each sign contributes at most (2+3k) r^k on the interval.
    j=n+1
    y=ratio*((j+1)/real(j))**2
    assert y<1
    return 2*(2+3*j)*(1+real(d)*j)*ratio**j/(1-y)
def geometric(p,cls,t,m=64):
    p['u']-=t
    p['ut']-=1
    arr,r=bg_values(t,m)
    tail=bg_tail(m,r*real(cls.R),cls.d)
    for name,a in zip(('pt','pb','ptt','ptb','pbb'),arr):
        p[name]+=trig_ball(cls,a,int(name in ('pb','ptb')),tail)
def slope_inputs(seg,left,right,cls,stock,acc,omega):
    """stock bounds the weighted first-order error, acc bounds
    the norm-zero Laplacian defect scaled by time squared per field."""
    p=seg.unscaled(cls,left,right)
    lo,hi=seg.trange(left,right)
    t=real(lo).union(real(hi))
    p.update(square_jet(p))
    geometric(p,cls,t)
    for name,weight in zip(fields,omega):
        g=stock/weight
        for l,rad in zip(suffixes,[hi**4*g/3,hi**3*g,hi**3*g,hi**2*acc/weight+hi**3*g/cls.d,hi**3*g/cls.d,hi**3*g/cls.d]):
            if name+l in p:p[name+l]=p[name+l].inflate(rad)
    # W = sqrt(Y) on the positive branch. H0 = W*/t^2.
    H0=p['w0']
    assert H0.constant_part()>0
    J=H0.inv()
    rad=J.bound()**2*real(stock/omega[4]/3)
    assert rad<real(Q(1,2))
    # sum_{j>=1} |binom(1/2,j)| r^j <= r
    H=H0.inflate(H0.bound()*rad)
    W=p['w'].inflate(H0.bound()*rad*real(hi)**2)
    y=W*W
    p['V']=8*W*y*(1-ell*y)**2
    p['Vp']=4*W*(1-ell*y)*(3-7*ell*y)
    p['t2Vp']=p['Vp']*cls.const(t*t)
    p['t2Vpp']=(6-60*ell*y+70*ell*ell*y*y)*H.inv()
    return p
