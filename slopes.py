"""Enclose the derivative budgets entering the Fourier energy inequality."""
from fractions import Fraction as Q
from functools import lru_cache
import time
from pathlib import Path
import equations as e
import jacobian as j
from algebra import Ball,real,ratup,positiveceil
from patch import Patch,slope_inputs
import sys,json
if not __debug__:raise RuntimeError('Assertions required.')
def envelope(cls,p):
    vals=e.evaluate(p,cls.const,cls.exp,lambda t,d,x:x.function(t,d),j.out,j.graph)
    E=dict(zip(j.data,vals))
    for i in range(5):
        assert E[i,'y'].norm()==0
        E[i,'y']=E[i,'V']*p['t2Vp']+E[i,'Vp']*p['t2Vpp']
    M=[[[Q(E[i,n+s].norm(),cls.S) for s in e.suffixes] for n in e.fields] for i in range(5)]
    # Lower bound of the signed diagonal minus the absolute off-diagonal
    # column sum of I-J_tt-J_tb*k1*k2-(J_bb-J_tt)*k2^2, k1^2+k2^2=1.
    col=[]
    for k,name in enumerate(e.fields):
        c=E[k,name+'bb']
        assert not c.mass or c.p==0
        upper=Q(c.norm()+min(0,2*c.constant_part()),cls.S)
        col.append(sum(row[k][3]+row[k][4]/2+
                       (row[k][5] if i!=k else max(Q(0),upper)) for i,row in enumerate(M)))
    return M,max(col)
def supersolution(E,weights):
    # Compute y(I-B)=omega, then prove y>=omega directly.
    mat=[[Q(i==j)-E[j][i][3] for j in range(5)]+[Q(weights[i])] for i in range(5)]
    for j in range(5):
        p=mat[j][j]
        assert p>0,('normal inversion lost',j,float(p),float(E[3][3][3]))
        mat[j]=[v/p for v in mat[j]]
        for i in range(5):
            if i==j:continue
            z=mat[i][j]
            mat[i]=[a-z*b for a,b in zip(mat[i],mat[j])]
    y=[row[5] for row in mat]
    for i in range(5):
        assert y[i]>=weights[i]
        assert y[i]-sum(E[j][i][3]*y[j] for j in range(5))==weights[i]
    return y
def bounds(seg,left,right,rho,K,d,stock,acc,omega):
    a,b=seg.trange(left,right)
    R=ratup(real(rho).exp(),10**8)
    Ball.configure(K,R,d,146)
    data=slope_inputs(seg,left,right,Ball,stock,acc,omega)
    tmax=e.evaluate(data,Ball.const,Ball.exp,lambda t,d,x:x.function(t,d),[e.small],e.tape([e.small]))[0].bound()
    E,loss=envelope(Ball,data)
    # This loss is a sufficient diagnostic only. The normal inverse
    # and the full four-coordinate symbol are tested separately.
    y=supersolution(E,omega)
    m=[[ratup(sum(y[i]*E[i][j][v] for i in range(5))/omega[j]) for v in range(6)] for j in range(5)]
    f=lambda h:max(row[h] for row in m)
    # bcoef angular coefficient of the energy, lambda decreasing strip slope.
    bb=f(5);tb=f(4)
    beta=max(Q(1),ratup(((real(tb)**2+4+real(bb)*4).sqrt()-real(tb))/2,10**5))
    lam=max(beta+tb,(1+bb)/beta)
    lam=ratup(lam,10**5)
    # c=3/t, all errors scaled by 1/t^3.
    sources=[row[0]*(b*b if j!=4 else 1) for j,row in enumerate(m)]
    L=max(f(1), (f(2)-(3*beta+3*lam)/b)/beta,Q(0))
    if a>0:L=max(L,(max(sources)-12)/(3*a))
    else:assert max(sources)<=12,('singular endpoint',max(sources))
    L=ratup(L,10**6)
    # cruder conversion to the unweighted (d=0) norm of the scaled
    # Laplacian error. Includes time and field weights.
    A=ratup(max(max(row[1]*b+row[4]*b/d,(row[2]+row[5]/d)*b/beta+sources[i]/3) for i,row in enumerate(m)),10**6)
    return dict(elliptic_loss=ratup(loss,10**12),rho=rho,R=R,lam=lam,beta=beta,bb=bb,tb=tb,growth=L,acc=A,
                gain=[ratup(v,10**10) for v in y],Vpp=m[-1][0],
                B=ratup(E[3][3][3]),bmax=max(E[i][k][3] for i in range(5) for k in range(5)),
                normal_factor=max(ratup(y[i]/omega[i],10**8) for i in range(5)),
                small=ratup(tmax,10**24),a=a,b=b)
def msg(i,out):
    print('seg',i,'a',round(float(out['a']),5),'rho',round(float(out['rho']),5),
          ' '.join(f'{n} {float(out[n]):.5g}' for n in ['lam','beta','growth','acc','B','Vpp','small']),flush=True)
if __name__=='__main__':
    t=time.perf_counter()
    K=int(sys.argv[1]) if len(sys.argv)>1 else 4
    n=int(sys.argv[2]) if len(sys.argv)>2 else 3
    for i in [27,26,25,23,21,18,16,13,10,7,5,2,1,0]:
        seg=Patch('f1',i)
        try:
            out=bounds(seg,Q(n-1,n),Q(1),Q(1,250)+Q(6,5)*(Q(2494,1000)-seg.lo),K,Q(1,32),Q('1e-9'),Q('2e-6'),[1]*5)
            msg(i,out)
        except AssertionError as ex:print('fail',i,ex)
    print('elapsed',time.perf_counter()-t)
