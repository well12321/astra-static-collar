"""Partial hodograph for a possible end of the two-dimensional local branch.
Variables X=(T, U_0...U_4, V_0...V_4, B_0...B_4).
t=T(r,theta), V=U_t, B=U_beta, and V_s,r=-alpha.
The five implicit variables q=(V_0,r,V_1,r,V_2,r,T_r,V_4,r).
G(X,X_theta,q)=0 is affine in q, including at T_r=0.
"""
from fractions import Fraction as Q
import equations as e
from model import ell
if not __debug__:raise RuntimeError('Assertions required.')
alpha=Q(3,5000) # 0.00060
def new(name):
    z=e.inject(name)
    e.all_vars[name]=z
    return z
def group(k,n):
    return [new(k+str(i)) for i in range(n)]
X=group('X',16);Z=group('Z',16);Y0=new('root')
q=group('Q',5)
V=X[6:11];U=X[1:6];B=X[11:]
w=Z[0]
zv=Z[6:11];zb=Z[11:]
R=q[3]
L=list(q);L[3]=e.enc(-alpha)
O=e.zero
Qb=[h-w*v for h,v in zip(zb,zv)]
def Gexpr():
    # Substitution and one directional derivative, treating w=theta derivative
    # of T as an input independent of the implicit variables.
    vals={}
    for k,key in enumerate(e.fields):
        for suff,var,delta in zip(e.suffixes,[U[k],V[k],B[k],O,zv[k],Qb[k]],
                   [O,O,O,L[k],-w*L[k],w*w*L[k]]):
            vals[key+suff]=(var,delta)
    vals['V']=(8*Y0*U[4]*(1-ell*U[4])**2,O)
    vals['Vp']=(4*Y0*(1-ell*U[4])*(3-7*ell*U[4]),O)
    tab={}
    for v,k,x,*u in e.eqs:
        if k=='var':tab[v]=vals[x];continue
        if k=='num':tab[v]=(v,O);continue
        a,b=tab[x]
        if k in ('+','*'):
            c,d=tab[u[0]]
            if k=='+':tab[v]=(a+c,b+d)
            else:tab[v]=(a*c,b*c+a*d)
        else:
            assert b is O
            tab[v]=(e.op(k,a),O)
    return [R*(Qb[i]-tab[v][0])+(1+w*w)*L[i]-tab[v][1] for i,v in enumerate(e.rhs)]
G=Gexpr()
F=[R]+[R*v for v in V]+L+[R*b-w*h for b,h in zip(zv,L)]
H=G+[X[6+i]*R for i in range(5)]+[R*b-w*h for b,h in zip(zv,L)]
varlist=lambda z:[e.nodes[x.id][2] for x in z]
xn=varlist(X);zn=varlist(Z);qn=varlist(q)
def jacobians():
    a=[];b=[]
    for v in G:
        dv=e.reverse(v)
        dv['X5']+=dv['root']/(2*Y0)
        a.extend(dv[k] for k in qn)
        b.extend(dv[k] for k in xn+zn)
    return a,b
Qcols,Jcols=jacobians()
linear=G+Qcols
constant_tape=e.tape(linear)
Jtape=e.tape(Jcols)
Gtape=e.tape(G)
Hfull=G+F
Htape=e.tape(Hfull)
def use(cls,x,y,r,w,out,tape):
    data=dict(zip(xn+zn+qn+['root'],[*x,*y,*r,w]))
    return e.evaluate(data,cls.const,cls.exp,lambda t,d,z:z.function(t,d),out,tape)
if __name__=='__main__':
    print('implicit',len(Gtape),'linear',len(constant_tape),'jac',len(Jtape))

