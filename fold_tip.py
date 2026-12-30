"""Geometric checks up to the first zero of T_r in a verified partial hodograph.
All tests use the exterior reflection line beta=0. The non-radial principal
symbols are estimated using T_r times the Schur complement, with cancellation
of the term quadratic in H_tt. No division by a collapsing Jacobian.
"""
from fractions import Fraction as Q
from pathlib import Path
from flint import arb
from algebra import real,ratup,Ball
from depth import cover,symmetric,show,upper,lower,show_pair
from model import a,eta,metadata
from symbol import coeffs
from hodograph import alpha
from fold_bounds import Part,solve,scale
from fold_verify import weights,D,entry_time
from atlas import read_atlas
import math,json,sys,csv
if not __debug__:raise RuntimeError('Assertions required.')
def state(p,rec,l,r):
    E=rec['E']
    x=cover(l,r)
    R=rec['disk']
    U=[];dU=[];ddU=[];rate=[]
    for i,pol in enumerate(p.polys):
        delta=real(E/weights[i])
        v=pol[0](x)+symmetric(delta)
        b=pol[1](x)/real(scale)+symmetric(delta/real(D+R))
        bb=2*pol[2](x)/real(scale**2)+symmetric(2*delta/real(R**2+2*D*R))
        v1=pol[0].derivative()(x)/real(p.h)+symmetric(real(rec['velocity'][i]))
        # Enforce exact parity, not a numeric approximation to it.
        if i<11:b=arb(0)
        else:v=bb=v1=arb(0)
        U.append(v);dU.append(b);ddU.append(bb);rate.append(v1)
    # The hodograph equation fixes this derivative identically.
    assert (rate[9]+real(alpha)).contains(0)
    rate[9]=-real(alpha)
    return U,dU,ddU,rate
def second(data):
    # T_rr by differentiating the first-order system at beta=0.
    X,Z,ZZ,r=data
    Ball.configure(0,Q(1),Q(0),140)
    J,imp=solve(list(map(Ball.const,X)),list(map(Ball.const,Z)))
    def back(v):
        return real(Q(v.constant_part(),v.S))+symmetric(real(Q(v.r,v.S)))
    A=[[back(v) for v in row] for row in J]
    def dot(row,x):return sum(u*v for u,v in zip(row,x))
    zr=[dot(row,Z+ZZ) if i>=11 else real(0) for i,row in enumerate(A)]
    return dot(A[0],r+zr)
def maxabs(x):return abs(x).upper()
def bound(data):
    X,Z,ZZ,r=data
    u,n,p,s,Y=X[1:6]
    ut,nt,pt,st,yt=X[6:11]
    ubb,nbb,pbb,sbb,ybb=Z[11:16]
    tr=r[0]
    assert tr.upper()>=0
    tr=cover(max(real(0),tr.lower()),tr.upper())
    c=(-u).exp();c2=c*c;v=c*st;w=c*yt;M=v*v;w2=w*w
    A,As,B1,B2,B3,B1s,B1ss,B2s,L,I,J,JM,JMM,LM,Qs,QM,QMs,QMM,PM,PMM=coeffs(s,M,Y,w2)
    C=s+real(a)
    assert C>0 and Y>0 and nt<0 and st<0 and LM>0 and M>0 and L>=1 and I>0
    # Use R=tr on the time-like parameter: H[0] and radial curvatures are scaled.
    H=[c2*(-real(alpha)-ut*st*tr),c2*(sbb+ut*st),c2*st*pt,c2*st*nt]
    h=H[0]
    assert h<0 and H[3]>0
    K0=[real(0),-c2*(r[6]+ubb*tr),-c2*(r[8]+(pt*pt-ut*pt)*tr),
                         -c2*(r[7]+(nt*nt-ut*nt)*tr)]
    K={(1,2):-c2*(pbb+ut*pt),(1,3):-c2*(nbb+ut*nt),(2,3):-c2*pt*nt}
    # T_r times each diagonal scalar principal coefficient transverse to t.
    transverse=[]
    for i in (1,2,3):
        j,k=[n for n in (1,2,3) if n!=i]
        b=H[j]+H[k]
        t=h+b*tr
        curv=K0[j]+K0[k]
        P2=(-2*PM+JM*M*w2)*tr
        P3=(2*Qs-2*QMs*M)*tr-4*QMM*M*h-4*QM*t
        P4=-2*B1*(curv+tr*K[j,k])-4*B2*M*curv
        P4+=(-6*B1s+4*B2s*M)*t+8*B3*M*h*b-2*B1ss*M*tr-8*B2s*M*h
        P4+=12*B2*(h*b+H[j]*H[k]*tr)
        transverse.append(P2+P3+P4)
    mu=A/4-(1+real(3).sqrt())*abs(B1*M)
    normal=A-2*M*B1
    assert mu>0 and normal>0
    k=B1+2*M*B2
    dstar=-C*(L+2*M*LM)/2
    hsum=sum(H[1:])
    b0=max(maxabs(dstar+k*(hsum-z)) for z in H[1:])
    # d_jk=k*h0+e_jk for j,k tangential, with e_jk bounded uniformly.
    e=max(maxabs(-As/2+B1s*M+B1*z) for z in H[1:])
    base=real(3).sqrt()*max(b0,e)
    # Interpolate from the exactly radial symbol by sin^2 of the angle.
    # The finite part changes at most by this amount per unit sin^2.
    finite=2*base*(base+real(2).sqrt()*e)/mu
    finite+=base**2*(2+real(3).sqrt())*abs(B1*M)/mu**2
    finite+=3*b0*b0/mu
    huge=8*abs(k*h)*b0/normal
    matter=(J*v*w)**2/I
    gap=min((x-(finite+matter)*tr-huge).lower() for x in transverse)
    # Leading coefficient of physical radial static tide using directly
    # T_r n_tt=r[7]. The bounded terms times T_r vanish at the zero.
    tidecore=c2*L**2*(r[7]-2*LM/L*c2*st*nt*real(alpha))
    scalarcore=-c2*L**2*(1+2*LM*M/L)*real(alpha)
    return dict(gap=gap,mu=mu,L=L,ut=ut,u=u,s=s,Y=Y,N=n.exp(),T=X[0],Tr=r[0],
                tide=tidecore,scalar=scalarcore,conformal=u.exp()/L)
def run(predict,cert,first_length,div=12):
    out=Path(cert)
    records=read_atlas(out/'dynamics.json')
    z0=json.loads((Path(first_length)/'result.json').read_text('utf8'))
    assert Q(z0['end'])==entry_time()
    bridge=read_atlas(out/'bridge.json')
    assert all(z0[k]==bridge[k]==v for k,v in metadata().items())
    pieces={i:Part(predict,i) for i in range(8)}
    left=Q(0);lo=Q(0);hi=None;covering=[]
    rows=[];fold=[]
    u0=None
    sign=1
    for rec in records:
        p=pieces[rec['i']]
        for k in range(div):
            l=rec['l']+(rec['r']-rec['l'])*Q(k,div)
            r=rec['l']+(rec['r']-rec['l'])*Q(k+1,div)
            a0,b0=p.trange(l,r)
            assert left==a0
            left=b0
            val=state(p,rec,l,r)
            tr=val[3][0]
            test=0
            if tr>0:
                assert sign==1
                lo=b0;test=1
            elif tr<0:
                test=-1
                if hi is None:hi=a0
                sign=-1
            else:
                assert sign!=-1
                sign=0
            if test<0:
                rows.append([str(a0),str(b0),show(lower(tr)),show(upper(tr)),test,'','','',''])
                continue
            res=bound(val)
            assert res['gap']>0,(a0,res['gap'])
            covering.append(res)
            if u0 is None:u0=state(p,rec,l,l)[0][1]
            if not test:
                tt=second(val)
                assert tt<0 and res['tide']>0 and res['scalar']<0,(a0,tt,res['tide'])
                res['Trr']=tt
                fold.append(res)
            rows.append([str(a0),str(b0),show(lower(tr)),show(upper(tr)),test,show(lower(res['gap'])),
                         show(upper(tt)) if not test else '',
                         show(lower(res['tide'])) if not test else '',show(upper(res['scalar'])) if not test else ''])
    assert left==1 and hi is not None and hi>lo and fold and sign==-1
    def band(seq,k):
        return cover(min(x[k].lower() for x in seq),max(x[k].upper() for x in seq))
    T=band(fold,'T');D0=T-real(entry_time())
    assert D0>0
    V=band(covering,'ut')
    L=band(covering,'L')
    def rate(z):return ((z*D0).exp()-1)/z
    assert V<0 and L>0
    ratio=(u0.exp()*cover(rate(V.lower()),rate(V.upper())))/L
    length=cover(*[Q(v) for v in z0['end_length']])+ratio
    ans=dict(r=[str(lo),str(hi)],proper_length=show_pair(length),extra_length=show_pair(ratio),
             subcells=len(rows),tip_cells=len(fold),min_scaled_gap=show(lower(band(covering,'gap'))),
             tip={key:show_pair(band(fold,key)) for key in ('T','Trr','tide','scalar','L','s','Y','N','conformal')},
             **metadata())
    (out/'limit.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    with (out/'tip.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow('r_lo r_hi Tr_lo Tr_hi sign gap_lo Trr_hi tidal_coeff_lo scalar_coeff_hi'.split())
        w.writerows(rows)
    print(json.dumps(ans,indent=1))
    return ans
if __name__=='__main__':run(*sys.argv[1:4],int(sys.argv[4]) if len(sys.argv)>4 else 12)

