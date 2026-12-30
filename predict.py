"""Produce a floating predictor with real Laurent coefficients. Only the
independent checker is used for the polynomial defect and continuation bounds.
No fitting to data in the previous report. Modes are cosine-even or i times odd.
"""
import numpy as np
from pathlib import Path
import math,time,sys,json
from functools import lru_cache
from fractions import Fraction as Q
import equations as e
from model import ir,ell,metadata
EL=float(ell)
from flint import arb,arb_series,ctx
if not __debug__:raise RuntimeError('Assertions required.')
def flat_series(left,width,order,modes):
    # Derivatives of log(1+e^{-t} cos(b)/20).
    with ctx.workprec(164):
        old=ctx.cap
        try:
            ctx.cap=order+3
            r=arb_series([-arb(str(left)),-arb(str(width))]).exp()*arb(str(ir))
            v=(1-r*r).sqrt()
            omega=v.inv()
            z=-(r/(v+1))
            pot=arb_series([1])
            for k in range(modes+1):
                a=omega*pot-int(k==0)
                b=-pot if k else 0*pot
                at=a.derivative()/arb(str(width))
                bt=b.derivative()/arb(str(width))
                bb=-k*b
                yield k,[a,b,at,bt,bb]
                pot=pot*z
        finally:ctx.cap=old
def flat(left,width,order,K):
    out=np.zeros((5,order+1,2*K+1))
    for k,values in flat_series(left,width,order,K):
        for m,val in enumerate(values):
            out[m,:,K+k]=[float(val[i]) for i in range(order+1)]
            out[m,:,K-k]=(-1 if m in (1,3) else 1)*out[m,:,K+k]
    return out
def basis(degree=9):
    # Replace one-variable functions by Horner polynomials in the
    # predictor only. Every coefficient is recomputed in the validator.
    memo={}
    for v,k,x,*u in e.shift_tape:
        if k=='var' or k=='num':w=v
        elif k.startswith('$'):
            c=e.fdseries(k[1:-1],int(k[-1]),degree)
            w=e.enc(c[-1])
            for h in c[-2::-1]:w=w*memo[x]+h
        elif k in ('+','*'):w=e.op(k,memo[x],memo[u[0]])
        else:w=e.op(k,memo[x])
        memo[v]=w
    roots=[memo[v] for v in e.shifted]
    ops=e.tape(roots)
    return ops,roots
def product(a,b):return np.convolve(a,b,'same')
def mixed(a,b,r):
    return sum((product(a[k],b[r-k]) for k in range(r+1)))
def unitary(x,k):
    m=len(x)//2
    h=x[m]
    z=x.copy();z[m]=0.
    if k=='inv':
        ratio=-z/h
        f=1/h
        gen=lambda n:1
    elif k=='exp':
        ratio=z;f=np.exp(h)
        gen=lambda n:1/n
    elif k=='sqrt':
        ratio=z/h;f=np.sqrt(h)
        gen=lambda n:(1.5-n)/n
    y=np.zeros_like(z);y[m]=f
    v=y.copy()
    for i in range(1,160):
        v=product(v,ratio)*gen(i)
        y+=v
        if np.max(abs(v))<1.e-90:break
    else:raise ValueError('large series')
    return y
class Space:
    def __init__(self,K,O,degree=9):
        self.K=K;self.O=O
        ops,roots=basis(degree)
        slot={v:i for i,(v,*_) in enumerate(ops)}
        self.buf=np.zeros((len(ops),O+1,2*K+1))
        self.roots=[slot[v] for v in roots]
        self.steps=[]
        parity={}
        for v,k,x,*u in ops:
            i=slot[v];dest=self.buf[i]
            if k=='var':
                parity[v]=int((x=='rb') or (len(x)>1 and x[1:].count('b')%2))
                self.steps.append(('v',dest,x,None))
            elif k=='num':
                dest[0,K]=float(x);parity[v]=0
            elif k in ('inv','exp'):
                assert parity[x]==0
                parity[v]=0;self.steps.append((k,dest,self.buf[slot[x]],None))
            elif k=='+':
                assert parity[x]==parity[u[0]],(v,k,x,u[0])
                parity[v]=parity[x]
                self.steps.append(('+',dest,self.buf[slot[x]],self.buf[slot[u[0]]]))
            elif k=='*':
                y=u[0]
                parity[v]=parity[x]^parity[y]
                if e.nodes[x.id][1]=='num':self.steps.append(('s',dest,float(e.nodes[x.id][2]),self.buf[slot[y]]))
                elif e.nodes[y.id][1]=='num':self.steps.append(('s',dest,float(e.nodes[y.id][2]),self.buf[slot[x]]))
                else:self.steps.append(('-' if parity[x] else '*',dest,self.buf[slot[x]],self.buf[slot[y]])) if parity[y] else self.steps.append(('*',dest,self.buf[slot[x]],self.buf[slot[y]]))
            else:raise ValueError(k)
    def step(self,r,arg):
        for k,dest,x,y in self.steps:
            if k=='+':dest[r]=x[r]+y[r]
            elif k=='*':dest[r]=mixed(x,y,r)
            elif k=='-':dest[r]=-mixed(x,y,r)
            elif k=='v':dest[r]=arg[x]
            elif k=='s':dest[r]=x*y[r]
            elif r==0:dest[0]=unitary(x[0],k)
            elif k=='inv':dest[r]=-product(dest[0],mixed(x[1:],dest,r-1))
            elif k=='exp':dest[r]=sum(i*product(x[i],dest[r-i]) for i in range(1,r+1))/r
        return self.buf[self.roots,r,:].copy()
def Vdata(y,w,n):
    # pot=8y*w*(1-y)^2  ;  vp=4w*(1-y)*(3-7y)
    c=mixed(y,w,n)
    f=mixed(y,y,n)
    yw=[mixed(y,w,i) for i in range(n)]+[c]
    x=[mixed(y,yw,i) for i in range(n+1)]
    v=8*(c-2*EL*x[n]+EL*EL*mixed(y,x,n))
    dp=12*w[n]-40*EL*c+28*EL*EL*x[n]
    return v,dp
def sym(r):return (r+r[...,::-1])*.5
def solveblock(K,coeff):
    # Matrix-valued Toeplitz compression, with central modes ordered first.
    k=np.arange(-K,K+1)
    ix=k[:,None]-k[None,:]
    A=np.eye(5*(2*K+1))-np.where((abs(ix)<=K)[:,None,:,None],
        coeff[:,:,np.clip(ix+K,0,2*K)].transpose(2,0,3,1),0.).reshape(5*(2*K+1),-1)
    ind=np.repeat(np.argsort(abs(k))*5,5)+np.tile(np.arange(5),len(k))
    from scipy.linalg import lu_factor,lu_solve
    lu=lu_factor(A[ind][:,ind])
    def run(y):
        v=np.empty(5*len(k))
        v[ind]=lu_solve(lu,y.T.ravel()[ind])
        return sym(v.reshape(-1,5).T)
    return run
def integrate(space,alpha,beta,initial):
    left=float(alpha);h=float(beta-alpha)
    K,L=space.K,space.O
    flat0=flat(str(alpha),str(beta-alpha),L,K)
    k=np.arange(-K,K+1)
    unit=(k==0)*1.
    xs=np.zeros((5,L+3,2*K+1))
    sq=np.zeros((L+3,2*K+1))
    if not left:
        xs[4,4,K]=h**4
        sq[2,K]=h**2
    else:
        xs[:,0],xs[:,1]=initial[0],initial[1]*h
        sq[0]=unitary(xs[4,0],'sqrt')
        inv=unitary(sq[0],'inv')
    def update_sqrt(n):
        if left:
            if n:sq[n]=product(xs[4,n]-sum(product(sq[i],sq[n-i]) for i in range(1,n)),inv)*.5
        elif n>=3:
            sq[n]=(xs[4,n+2]-sum(product(sq[i],sq[n+2-i]) for i in range(3,n)))/(2*h*h)
    def args(r):
        ft=xs[:,r+1]*(r+1)/h
        ftt=xs[:,r+2]*(r+1)*(r+2)/(h*h)
        a={z+l:w[j].copy() for j,z in enumerate(e.fields) for l,w in zip(e.suffixes,[xs[:,r],ft,k*xs[:,r],ftt,k*ft,-k*k*xs[:,r]])}
        a['rt']=a['pt'].copy();a['rb']=a['pb'].copy()
        if r==0:
            a['u'][K]-=left;a['ut'][K]-=1
        if r==1:a['u'][K]-=h
        for i,l in enumerate(('pt','pb','ptt','ptb','pbb')):a[l]+=flat0[i,r]
        a['V'],a['Vp']=Vdata(xs[4],sq,r)
        return a
    for r in range(L+1):
        if not left and r<3:
            space.step(r,args(r));continue
        update_sqrt(r)
        arg=args(r)
        calc=space.step(r,arg)
        v=calc+k*k*xs[:,r]
        if left:
            if r==0:
                G=np.empty((5,5,2*K+1))
                for i,name in enumerate(e.fields):
                    a1={**arg,name+'tt':arg[name+'tt']+unit}
                    G[:,i]=space.step(0,a1)-calc
                solver=solveblock(K,G)
            w=solver(v)
        else:
            w=sym(v)
            w[-1]/=1-6/((r+1)*(r+2))
        xs[:,r+2]=w*h*h/((r+1)*(r+2))
        if not left:update_sqrt(r)
        space.step(r,args(r))
    if left:
        update_sqrt(L+1);update_sqrt(L+2)
    else:sq=sq[:L+1]
    out=np.stack([xs.sum(axis=1),(xs[:,1:]*np.arange(1,L+3)[None,:,None]).sum(axis=1)/h])
    return xs,sq,out

def intervals():
    return [Q(0)]+[Q(i,1000) for i in [120,152,192,242,305,385,485,610,760,910,1060,1210,1360,1510,1660,1810,1950,2070,2170,2250,2310,2360,2400,2430,2454,2472,2485,2494]]
def run(path,K=42,L=25,degree=9,grid=None):
    space=Space(K,L,degree);initial=None
    path=Path(path);path.mkdir(exist_ok=True)
    start=time.perf_counter()
    if grid is None:grid=intervals()
    table=[]
    for i,(a,b) in enumerate(zip(grid,grid[1:])):
        xs,sq,initial=integrate(space,a,b,initial)
        assert np.isfinite(xs).all() and np.isfinite(sq).all()
        np.savez(path/('seg%02d.npz'%i),xs=xs,sq=sq,ends=np.array([a.numerator,a.denominator,b.numerator,b.denominator]))
        a0=initial[0].sum(axis=1)
        mod=np.max(abs(xs[:,-1,:]))
        last=max(np.max(abs(xs[:,:,0])),np.max(abs(sq[:,0])))
        print(i,float(b),'u,n,P,s,Y',*(f'{x:.10g}' for x in a0),'top',f'{mod:.3g}',f'{last:.3g}',round(time.perf_counter()-start,2),flush=True)
        table.append([str(a),str(b),*map(float,a0),float(mod),float(last)])
    (path/'run.json').write_text(json.dumps(dict(K=K,L=L,degree=degree,segments=table,**metadata()),indent=1),encoding='utf8')
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))
