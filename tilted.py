"""Off-shell checks in tilted normal directions, not part of the proof.
Test quasilinearity in all pure normal accelerations, symmetry of the
principal Euler matrix and independence from mixed derivatives. Also test
the symmetry of dA_ij/dC_k identifying all three independent field slots.
"""
from pathlib import Path
import sys,csv
import numpy as np
import equations as e
from fast import potential,Vfields,compile_array,a
if not __debug__:raise RuntimeError('Assertions required')
def run(dest):
    rng=np.random.default_rng(18092114);N=144
    z=lambda: rng.uniform(-1,1,(5,N))
    U,T,B,X,W,Z=[z() for i in range(6)]
    U[3]*=.018;U[4]=.85+.63*U[4]
    T[3]*=.05*np.exp(U[0]);B[3]*=.05*np.exp(U[0])
    angle=rng.uniform(-np.pi,np.pi,N)
    c=np.cos(angle);s=np.sin(angle)
    a0=U[3]+float(a);F=1+float(a)*U[3]+.5*U[3]*U[3]
    L=compile_array(e.rhs,15)
    def pre(v):
        i,j,k,r,y=v
        return np.stack([-F*(j+k)-a0*r,-F*(i+k)-a0*r,-F*(i+j)-a0*r,r-a0*(i+j+k),y])
    def fun(x,h,t):
        tt=c*c*x-2*c*s*h+s*s*t
        tb=c*s*(x-t)+(c*c-s*s)*h
        bb=s*s*x+2*c*s*h+c*c*t
        return pre(x+t-np.array(L(Vfields(U,T,B,tt,tb,bb))))
    basis=np.eye(5)[:,:,None]
    def A(h,q):return np.stack([fun(X+v,h,q)-fun(X,h,q) for v in basis],axis=1)
    mat=A(W,Z)
    test=z()
    f=np.stack([A(W,Z+v)-mat for v in basis],axis=2)
    maxerr=lambda val:np.max(abs(val).reshape((-1,N)),axis=0)
    checks=[maxerr(fun(X+test,W,Z)-fun(X,W,Z)-np.einsum('ijk,jk->ik',mat,test)),
            maxerr(mat-np.swapaxes(mat,0,1)),maxerr(A(W+z(),Z)-mat),
            maxerr(f-np.swapaxes(f,1,2)),maxerr(f-np.swapaxes(f,0,2))]
    errs=np.array(checks)
    assert np.max(errs)<1.e-10
    print('maxima',errs.max(axis=1),flush=True)
    with Path(dest).open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.writer(fp);w.writerow('angle affine symmetric mixed perm_jk perm_ik'.split())
        w.writerows(np.vstack([angle,errs]).T)
if __name__=='__main__':run(sys.argv[1])

