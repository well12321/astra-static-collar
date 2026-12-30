"""Two-Killing reduction in conformal coordinates.
Build the Euler equations from a Lagrangian linear in second derivatives.
Only the eta-dependent remainder needs automatic differentiation.
The five fields are (u,n,p,s,Y), with p=log(azimuthal scale/R0).
For numerical applications the main Laplacians are isolated.
No symbolic third derivatives are included in the numerical graph.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from collections import Counter
from operator import add,mul
if not __debug__: raise RuntimeError("Keep Python assertions enabled.")
fields=('u','n','p','s','y')
suffixes=('', 't','b','tt','tb','bb')
names=tuple(k+i for k in fields for i in suffixes)+('V','Vp')
tags=('h','g','w','b','L','l','ld','I','J')
from model import a,eta,FORM

# Exact series at t=0, where t=eta M^2/(4F).
# r=t*(1+4*r*A(r))^2, A(r)=sum (-r)^j/(2*j+1).
# Lagrange inversion is unnecessary. The differential identity
# 4*t*L' = L*((1+r)*L^2/(1-3*r)-1) gives a triangular implementation.
@lru_cache(None)
def coef(N=24):
    # Write as 4t L'(1-3r) = (L^3-L)+r(L^3+3L).
    # At order i, (4i-2)*L_i = (lower terms of L^3)
    #                  + [r*(L^3+3L)]_i +12 [r*t*L']_i .
    def prod(x,y,i):return sum((x[k]*y[i-k] for k in range(i+1)),Q(0))
    L=[Q(1)]+[Q(0)]*N
    L2=L.copy();L3=L.copy();r=[Q(0)]*(N+1);I=L.copy()
    for i in range(1,N+1):
        r[i]=prod(L2,L2,i-1)
        low=prod(L2,L,i)+prod(L,L,i)
        L[i]=(low+sum(r[k]*(L3[i-k]+(3+12*(i-k))*L[i-k]) for k in range(1,i+1)))/(4*i-2)
        L2[i]=prod(L,L,i)
        L3[i]=prod(L2,L,i)
        I[i]=-prod(I,L,i)
    out={k:[] for k in tags}
    for i in range(1,N+1):
        g=I[i]+prod(r,I,i)
        h=L[i]+prod(r,L,i)
        assert h==(1-4*i)*g
        b=(1-i)*g
        l=L[i]-b
        w=L[i]+4*i*l
        for key,value in zip(tags,(h,g,w,b,L[i],l,i*l,I[i],L[i]-I[i])):
            out[key].append(value)
    assert out['L'][0]==2 and out['w'][0]==10
    return out

class Expr:
    __slots__=('id',)
    def __init__(self,i):self.id=i
    def __add__(self,b):return op('+',self,enc(b))
    __radd__=__add__
    def __mul__(self,b):return op('*',self,enc(b))
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __pow__(self,n):
        if n==0:return one
        if n==1:return self
        if n==-1:return op('inv',self)
        if n<0:return (self**(-n))**-1
        c=self**(n//2)
        return (c*c)*self if n%2 else c*c
    def __truediv__(self,b):return self*(enc(b)**(-1))
    def __rtruediv__(self,b):return enc(b)*(self**-1)
    def __repr__(self):return 'v'+str(self.id)

nodes=[]
@lru_cache(None)
def raw(k,*args):
    v=Expr(len(nodes))
    nodes.append((v,k,*args))
    return v
def op(k,x,y=None):
    if k=='+':
        if x is zero:return y
        if y is zero:return x
    if k=='*':
        if x is zero or y is zero:return zero
        if x is one:return y
        if y is one:return x
    if k in ('+','*'):
        if x.id>y.id:x,y=y,x
        if nodes[y.id][1]=='num' and nodes[x.id][1]=='num':
            return enc((add if k=='+' else mul)(nodes[x.id][2],nodes[y.id][2]))
        return raw(k,x,y)
    return raw(k,x)
def enc(x):return x if isinstance(x,Expr) else raw('num',Q(x))
zero=enc(0);one=enc(1)
def exp(x):return op('exp',x)
def func(key,z,i=0):return op('$'+key+str(i),z)
all_vars={name:raw('var',name) for name in names}
def v(k):return all_vars[k]
def inject(k):return raw('var',k)
def grad(k):return [v(k+t) for t in 'tb']
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def plus(a,b):return [x+y for x,y in zip(a,b)]
def sensitivity(node):
    v,k,*arg=node
    if k in ('var','num'):return ()
    x=arg[0]
    if k=='+':return ((x,one),(arg[1],one))
    if k=='*':return ((x,arg[1]),(arg[1],x))
    if k=='exp':return ((x,v),)
    if k=='inv':return ((x,-(v*v)),)
    if k.startswith('$'):
        return ((x,func(k[1:-1],x,1+int(k[-1]))),)
    raise TypeError(k)
def reverse(e):
    bar={e:one}
    for node in reversed(nodes[:e.id+1]):
        current=node[0]
        if current not in bar:continue
        for arg,scale in sensitivity(node):
            bar[arg]=bar.get(arg,zero)+scale*bar[current]
    return {k:bar.get(all_vars[k],zero) for k in all_vars}
@lru_cache(None)
def derivative(e,i):
    vv,kind,*args=nodes[e.id]
    if kind=='num':return zero
    if kind=='var':
        key=args[0]
        if key=='V':return v('Vp')*v('y'+i)
        if key=='Vp':raise ValueError('Unexpected V second derivative')
        if len(key)>=3:return zero
        key=(key+i).replace('bt','tb')
        return v(key)
    return sum((derivative(q,i)*c for q,c in sensitivity(nodes[e.id])),zero)
def D(e,i):
    return derivative(e,i)+(v('n'+i)+v('p'+i))*e

def remainder(form=FORM):
    # Coordinates t,b form the conformal plane. The lapse is exp(n).
    u=v('u');s=v('s');F=1+a*s+s*s/2;C=a+s
    B,N,P,S,Y=map(grad,fields)
    X=plus(N,P)
    q=dot(S,S);K=eta/4*exp(-4*u);t=K*q*q/F
    h,g,w,b,L,l,ld,I,J=[func(key,t) for key in tags]
    nv=dot(N,S);pv=dot(P,S)
    Hv=[v('stt')*S[0]+v('stb')*S[1],v('stb')*S[0]+v('sbb')*S[1]]
    j=dot(Hv,S)
    T=v('stt')+v('sbb')
    Z=[v('sbb')*S[0]-v('stb')*S[1],v('stt')*S[1]-v('stb')*S[0]]
    A=exp(2*u)*(v('V')+s*s/2)
    L1=K*q*(q*(h*dot(B,X)+g*dot(N,P))+(h-g)*nv*pv+h*dot(Z,X))
    if form=='short':
        L1+=C*K*q/F*L*(q*(dot(B,S)+dot(S,X)+T)-j)
        L1-=q*t*L/2
    elif form=='long':
        L1+=C*K*q/F*(q*(w*dot(B,S)+b*(dot(S,X)+T))-w*j)
        L1-=q*t*(L/2+l-C*C*ld/F)
    else:raise ValueError(form)
    L1-=t*I*(A+dot(Y,Y)/2)+K*q/(2*F)*J*dot(S,Y)**2
    return L1,t

def euler(L1):
    r=reverse(L1)
    out=[]
    for name in fields:
        val=r[name]-D(r[name+'t'],'t')-D(r[name+'b'],'b')
        if name in ('n','p'):val+=L1
        if name=='y':val+=r['V']*v('Vp')
        if name=='s':
            for pair in ('tt','tb','bb'):
                val+=D(D(r['s'+pair],pair[0]),pair[1])
        out.append(val)
    return out

def leading(corr,split=False):
    # Solve the eta=0 trace block exactly; keep eta terms implicit.
    U,N,P,S,Y=corr
    u=v('u');s=v('s')
    b,n,p,r,y=map(grad,fields)
    X=plus(n,p)
    q=dot(r,r);h=dot(y,y)
    F=1+a*s+s*s/2;C=a+s
    E=exp(2*u);A=E*(v('V')+s*s/2)
    ds=-dot(X,r)+(2*F*(E*s-S)+C*(U+N+P-4*q-h-4*A))/(2*F+3*C*C)
    dn=-dot(n,X)+(-2*C*dot(n,r)-C*dot(X,r)-q-2*A-C*ds+U+P-N)/(2*F)
    dp=-dot(p,X)+(-2*C*dot(p,r)-C*dot(X,r)-q-2*A-C*ds+U+N-P)/(2*F)
    if split:
        # p = p* + P. The flat background has Delta p* = -|grad p*|^2.
        d=[inject('rt'),inject('rb')]
        flat_removed=-dot(p,n)-2*dot(d,p)+dot(d,d)
        dp=flat_removed+(-2*C*dot(p,r)-C*dot(X,r)-q-2*A-C*ds+U+N-P)/(2*F)
    du=dot(n,p)+(C*dot(r,X)-2*q-h-C*ds+N+P-U)/(2*F)
    dy=-dot(X,y)+E*v('Vp')-Y
    return [du,dn,dp,ds,dy]

def tape(expressions):
    todo=set(expressions)
    rows=[]
    for node in reversed(nodes):
        vv,k,*args=node
        if vv not in todo:continue
        rows.append(node)
        if k not in ('num','var'):todo.update(args)
    return list(reversed(rows))
R1,small=remainder()
corr=euler(R1)
rhs=leading(corr)
eqs=tape(rhs)
shifted=leading(corr,True)
shift_tape=tape(shifted)
def evaluate(inputs,scalar,exponential,coeff,extra=None,graph=None):
    data={}
    for row in (eqs if graph is None else graph):
        vv,k,x=row[:3]
        if k=='*':z=data[x]*data[row[3]]
        elif k=='+':z=data[x]+data[row[3]]
        elif k=='var':z=inputs[x]
        elif k=='num':z=scalar(x)
        elif k=='exp':z=exponential(data[x])
        elif k=='inv':z=data[x]**-1
        else:z=coeff(k[1:-1],int(k[-1]),data[x])
        data[vv]=z
    return [data[vv] for vv in (rhs if extra is None else extra)]
def fdseries(tag,d,N):
    return [val*Q(factorial(k),factorial(k-d)) for k,val in enumerate(coef(N)[tag]) if k>=d]
if __name__=='__main__':
    print('Remainder',len(tape([R1])),'Euler',len(tape(corr)),'solved',len(eqs))
    print(Counter(x[1] for x in eqs))
    print(coef(4))
