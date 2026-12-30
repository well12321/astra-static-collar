"""Rigorous full residuals of the finite predictors on closed patches.
Time powers of x=(t-a)/h. Laurent coefficients are multiplied by R^k,
including for negative k. Use reflection *only on the final residual*
to recover the two-sided norm. Exact integer multiplication by Kronecker
substitution, with every discarded term paid for in the norm.
"""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Q
from flint import arb,ctx,fmpz_poly
from algebra import Ball,real,near,coefficient,ceildiv,positiveceil,ratup
from patch import Patch,square_jet,bg_values,bg_tail
from atlas import read_atlas,DELTA
from predict import flat_series
from model import ell,metadata
import math,time,sys,json
import equations as e
if not __debug__:raise RuntimeError('Keep assertions enabled.')

class Block(Ball):
    __slots__=('k',)
    @classmethod
    def configure(cls,K,R,d,bits=107,degree=27):
        cls.K=K;cls.R=R;cls.d=d;cls.bits=bits;cls.S=1<<bits
        cls.zero=((0,),)
        cls.rcache={}
        cls.D=degree
        assert d.numerator==1
        cls.m=d.denominator
        cls.ops=0
    def __init__(self,a,r=0,p=0,mass=None):
        self.k=k=len(a[0])//2
        self.r=r;self.p=p
        self.a=a
        if mass is None:
            w=[self.m+abs(i) for i in range(-k,k+1)]
            mass=ceildiv(sum(abs(v)*z for row in a for v,z in zip(row,w)),self.m)
        self.mass=mass
    def constant_part(self):return self.a[0][self.k]
    @classmethod
    def const(cls,x):
        if isinstance(x,cls):return x
        cached=isinstance(x,(int,Q))
        if cached and x in cls.rcache:return cls.rcache[x]
        if cached:
            u=Q(x)*cls.S
            v=near(u.numerator,u.denominator);r=int(u.denominator!=1)
        else:v,r=coefficient(x,cls.S)
        y=cls(((v,),),r,0,abs(v))
        if cached:cls.rcache[x]=y
        return y
    def __neg__(self):
        return Block([[-x for x in a] for a in self.a],self.r,self.p,self.mass)
    def __add__(self,b):
        if not isinstance(b,Block):b=Block.const(b)
        if not self.mass:return b.absorb(self.r)
        if not b.mass:return self.absorb(b.r)
        assert self.p==b.p
        k=max(self.k,b.k)
        a0=self.a;a1=b.a
        if len(a0)>=len(a1):u,v=a0,a1;d0,d1=k-self.k,k-b.k
        else:u,v=a1,a0;d0,d1=k-b.k,k-self.k
        pre=[0]*d0;res=[pre+list(row)+pre for row in u]
        for i,row in enumerate(v):
            rr=res[i]
            for j,x in enumerate(row,d1):rr[j]+=x
        return Block(res,self.r+b.r,self.p)
    __radd__=__add__
    def __mul__(self,b):
        if not isinstance(b,Block):b=Block.const(b)
        S=self.S
        r=ceildiv(self.norm()*b.r+b.mass*self.r,S)
        p=self.p^b.p
        if not self.mass or not b.mass:return Block(self.zero,r,p,0)
        if self.mass*b.mass<=40*S:
            return Block(self.zero,r+ceildiv(self.mass*b.mass,S),p,0)
        neg=self.p and b.p
        if len(self.a)==1 and not self.k or len(b.a)==1 and not b.k:
            if len(self.a)==1 and not self.k:n=self.a[0][0];z=b
            else:n=b.a[0][0];z=self
            if neg:n=-n
            if n%S==0:
                factor=n//S
                return Block([[x*factor for x in row] for row in z.a],r,p,z.mass*abs(factor))
            val=[[(x*n+(S>>1))>>self.bits for x in row] for row in z.a]
            rnd=ceildiv(len(val)*(2*z.k+1)*(self.m+z.k),2*self.m)
            return Block(val,r+rnd,p)
        Block.ops+=1
        k=self.k+b.k
        width=2*k+1
        def linear(z,m):
            gap=[0]*(2*m)
            return fmpz_poly([q for row in z for q in list(row)+gap])
        pr=linear(self.a,b.k)*linear(b.a,self.k)
        if neg:pr=-pr
        terms=list(map(int,pr.coeffs()))
        nr=len(self.a)+len(b.a)-1
        assert len(terms)<=nr*width
        terms.extend([0]*(nr*width-len(terms)))
        # All coefficients in a time row carry weights (1+|k|/m).
        cutoff=min(k,self.K)
        top=min(nr,self.D+1)
        offset=k-cutoff
        w=[self.m+abs(i) for i in range(-k,k+1)]
        drop=0;out=[]
        half=S>>1;bits=self.bits
        for i in range(nr):
            row=terms[i*width:(i+1)*width]
            if i>=top:
                drop+=sum(abs(v)*a for v,a in zip(row,w) if v)
                continue
            if offset:
                drop+=sum((abs(row[l])+abs(row[-1-l]))*w[l] for l in range(offset))
                row=row[offset:width-offset]
            out.append([(t+half)>>bits for t in row])
        # Each retained rounded integer contributes at most half a unit.
        r+=ceildiv(2*drop+top*(2*cutoff+1)*(self.m+cutoff)*S,2*self.m*S)
        while len(out)>1 and not any(out[-1]):out.pop()
        c=0
        while c<cutoff and all(not row[c] and not row[-1-c] for row in out):c+=1
        if c:out=[row[c:-c] for row in out]
        return Block(out,r,p)
    __rmul__=__mul__
    @classmethod
    def load(cls,rows,parity=0,tail=0):
        """Input column k contains nonnegative Fourier mode k in ascending time order."""
        K=cls.K;M=cls.m;s=cls.S
        val=[[0]*(2*K+1) for _ in range(cls.D+1)]
        radius=real(tail)*s
        R=real(cls.R)
        for k,row in enumerate(rows):
            for l in ((k,-k) if k else (0,)):
                w=R**l*(-1 if parity and l<0 else 1)
                for j,y in enumerate(row):
                    if not y:continue
                    z=real(y)*w
                    if abs(l)<=K and j<=cls.D:
                        n,er=coefficient(z,s)
                        val[j][K+l]=n
                    else:er=abs(z)*s
                    radius+=real(er)*(M+k)/M
        return cls(val,positiveceil(radius),parity)
def derivatives(p,name):
    y=p.data[name];h=p.h
    ans={}
    for m,der in enumerate(('','t','tt')):
        for j in range(3-m):
            rows=[[v*(k**j)*(-1 if j==2 else 1) for v in row] for k,row in enumerate(y)]
            ans[name+der+'b'*j]=Block.load(rows,int(j==1))
        y=[[v*(a+1)/h for a,v in enumerate(row[1:])] for row in y]
    return ans

def back(p):
    # In each angular mode the time coefficients at x=-1 all have
    # the same sign. This follows also by expanding omega and |r| in
    # nonnegative powers of exp(-t)/20. No cancellation in the l1 tail.
    K,D=Block.K,Block.D
    coeff=[[] for _ in range(5)]
    for k,arr in flat_series(str(p.lo),str(p.h),D,K):
        for j,v in enumerate(arr):coeff[j].append([v[i] for i in range(D+1)])
    box,r=bg_values(p.lo-p.h,K)
    R=real(Block.R)
    limit=bg_tail(K,r*R,Block.d)
    ans={}
    for i,name in enumerate(('pt','pb','ptt','ptb','pbb')):
        tail=limit
        for k in range(K+1):
            v=abs(box[i][k])-sum(abs(t) for t in coeff[i][k])
            # Outward absolute value may increase this bound harmlessly.
            tail+=abs(v)*(1+real(Block.d)*k)*(R**k+R**(-k) if k else 1)
        ans[name]=Block.load(coeff[i],int(i in (1,3)),tail)
    return ans
def run_patch(p,records,K=None,D=None,precision=107,log=False):
    t0=time.perf_counter()
    # The largest certified weight in all subintervals.
    R=max(u['R'] for u in records)
    K=p.K if K is None else K
    D=max(len(v[0]) for v in p.data.values())-1 if D is None else D
    Block.configure(K,R,DELTA,precision,D)
    a={}
    for name in p.data:a.update(derivatives(p,name))
    a.update(square_jet(a))
    a['u']-=Block.load([[p.lo,p.h]])
    a['ut']-=1
    a['rt']=a['pt'];a['rb']=a['pb']
    ptt,pbb=a['ptt'],a['pbb']
    for name,h in back(p).items():a[name]+=h
    w=a['w'];y=a['y']
    a['V']=8*w*y*(1-ell*y)**2
    a['Vp']=4*w*(1-ell*y)*(3-7*ell*y)
    if log:print('setup',time.perf_counter()-t0,'width',K,'degree',D,'R',float(R),flush=True)
    vals=e.evaluate(a,Block.const,Block.exp,lambda t,d,x:x.function(t,d),e.shifted,e.shift_tape)
    defects=[]
    for k,y0 in zip(e.fields,vals):
        z=y0-ptt-pbb if k=='p' else y0-a[k+'tt']-a[k+'bb']
        assert not z.p or not z.mass
        if log:print(k,'positive side',float(z.mass/Block.S),'err',float(z.r/Block.S),flush=True)
        defects.append(2*Q(z.norm(),Block.S))
    result=dict(index=p.index,K=K,D=D,precision=precision,weight=R,defect=defects,**metadata())
    print('defect',p.index,*('%.3g'%float(v) for v in defects),'nmult',Block.ops,'seconds',round(time.perf_counter()-t0,2),flush=True)
    return result
def run(path,atlas,dest,indices=None,degree=None,modes=None,precision=107,log=False):
    out=Path(dest);out.mkdir(exist_ok=True)
    rows=read_atlas(atlas)['records']
    if indices is None:indices=sorted(set(u['segment'] for u in rows))
    for i in indices:
        seg=Patch(path,i)
        rec=run_patch(seg,[r for r in rows if r['segment']==i],modes,degree,precision,log)
        (out/('defect%02d.json'%i)).write_text(json.dumps(rec,default=str),encoding='utf8')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3],list(map(int,sys.argv[4:])) or None,log=True)

