"""Static principal symbol along the exterior reflection line.
Use the *four-dimensional* second order frame, with Riemannian time.
Coordinate gauge is removed on the subspace transverse to a given real
covector. No assumption on its azimuthal component is made.
"""
import csv,sys,math,json
from pathlib import Path
from fractions import Fraction as Q
from flint import arb,arb_series,ctx
from algebra import real
from model import eta,a,ell,ir,metadata
from equations import coef
from depth import Analysis,cosvalue,cover,symmetric,show,upper,lower,show_pair
from atlas import DELTA,ACC
if not __debug__:raise RuntimeError('Assertions required.')

def reflection_jet(p,l,h,E,acc=ACC,sign=1):
    lo,hi=p.trange(l,h)
    t=cover(lo,hi)
    eps=symmetric(real(E*hi**4/3))
    dep=symmetric(real(E*hi**3))
    bb=symmetric(real(E*hi**3/DELTA))
    tt=symmetric(real(E*hi**3/DELTA+acc*hi**2))
    x=cover(l,h)
    def value(n,ang=0):
        vals=p.polys[n]
        if ang:return cosvalue([-k*k*v(x) for k,v in enumerate(vals)],sign)
        return cosvalue([v(x) for v in vals],sign)
    def jet(n):
        return (value(n)+eps,value(n+'t')+dep,value(n+'tt')+tt,value(n,2)+bb)
    u0,ut,utt,ubb=jet('u')
    u=u0-t;ut-=1
    n,nt,ntt,nbb=jet('n')
    p0,pt,ptt,pbb=jet('p')
    c=sign*real(ir)*(-t).exp()
    pt-=c/(1+c);ptt+=c/(1+c)**2;pbb-=c/(1+c)
    s,st,stt,sbb=jet('s')
    w=value('w');Y=w*w+eps;Yt=2*w*value('wt')+dep
    # |Y| is used only to enlarge a ball when a cell contains the endpoint.
    v2=(-2*u).exp()
    v=(-u).exp()*st; y=(-u).exp()*Yt
    H=[v2*k for k in (stt-ut*st,sbb+ut*st,pt*st,nt*st)]
    sec=[[real(0)]*4 for i in range(4)]
    for i,j,z in [(0,1,-utt-ubb),(0,2,-ptt-pt*pt+ut*pt),
                  (1,2,-pbb-ut*pt),(0,3,-ntt-nt*nt+ut*nt),
                  (1,3,-nbb-ut*nt),(2,3,-pt*nt)]:
        sec[i][j]=sec[j][i]=z*v2
    return s,v,Y,y,H,sec

NTERM=14
cache=coef(NTERM)
def coeffs(s,M,Y,w2):
    """At fixed s return the indicated partial derivatives w.r.t. M.
    Each omitted derivative has radius <=1e-17; see paper for the Cauchy disks.
    This implementation can be used only in the domain checked below.
    """
    assert abs(M)<real(Q(1,100)) and abs(s)<real(Q(1,50))
    assert abs(a)<=Q(1,10) and abs(eta)<=1 and ell<=2 and abs(Y)<2 and abs(w2)<400
    F=1+real(a)*s+s*s/2;C=s+real(a)
    # sqrt(abs(interval)) at 0 requires a nonnegative enclosure.
    if Y>0:V=8*Y*Y.sqrt()*(1-real(ell)*Y)**2
    else:V=symmetric(8*abs(Y).upper()**real(Q(3,2))*(1+real(ell)*abs(Y).upper())**2)
    G=real(eta/4)/F
    T=G*M*M
    assert abs(T)<real(Q(1,10000))
    # Build ordinary M derivatives directly (no division by M).
    A=F;As=C;B1=B2=B3=B1s=B1ss=B2s=real(0)
    L=I=real(1);J=JM=JMM=LM=real(0)
    Qs=QM=QMs=QMM=real(0)
    PM=real(Q(-1,2));PMM=real(0)
    m=[arb(1)]
    for j in range(2*NTERM+1):m.append(m[-1]*M)
    g0=real(1)
    data=cache
    for i in range(1,NTERM+1):
        j=2*i
        g0=g0*G
        # d^k/dM^k of coefficient * M^degree
        def d(n,k):return g0*(math.prod(range(n-k+1,n+1))*m[n-k]) if n>=k else real(0)
        x0=d(j,0);x1=d(j,1);x2=d(j,2);x3=d(j,3)
        gp,lp,ip,jp,ellp=[real(data[name][i-1]) for name in ('g','L','I','J','l')]
        L+=lp*x0;LM+=lp*x1;I+=ip*x0
        J+=jp*d(j-1,0);JM+=jp*d(j-1,1);JMM+=jp*d(j-1,2)
        A+=F*gp*x0
        B1+=F*gp*x1;B2+=F*gp*x2;B3+=F*gp*x3
        c=1-i*C*C/F
        As+=C*(1-i)*gp*x0
        B1s+=C*(1-i)*gp*x1; B1ss+=(1-i)*gp*c*x1;B2s+=C*(1-i)*gp*x2
        q=ellp*real(Q(4*i+1,4*i))
        Qs+=q*c*x0;QM+=q*C*x1;QMs+=q*c*x1;QMM+=q*C*x2
        # P_0 plus -I*(|dY|^2/2+V). The alignment term is separate.
        fact=-lp/2+ellp*c/(4*i)
        b=-ip*((s*s+w2)/2+V)
        PM+=fact*d(j+1,1)+b*x1
        PMM+=fact*d(j+1,2)+b*x2
    def pad(x):return x+symmetric(real(Q(1,10**17)))
    return tuple(map(pad,(A,As,B1,B2,B3,B1s,B1ss,B2s,L,I,J,JM,JMM,LM,Qs,QM,QMs,QMM,PM,PMM)))
def coefficients(s,v,Y,w,H,sec):
    """Four diagonal entries of the s-s symbol, and off-block norm bounds."""
    M=v*v;w2=w*w
    A,As,B1,B2,B3,B1s,B1ss,B2s,L,I,J,JM,JMM,LM,Qs,QM,QMs,QMM,PM,PMM=coeffs(s,M,Y,w2)
    Ric=list(map(sum,sec));R=sum(Ric)
    tr=sum(H);h=H[0]
    T=[tr-x for x in H]
    e2=tr**2-sum(x*x for x in H)
    vals=[]
    for i in range(4):
        d=int(i==0)
        x=-2*PM-4*M*PMM*d+JM*M*w2+d*w2*(2*M*M*JMM+4*M*JM+J)
        z=2*Qs-2*QMs*M-4*QMM*M*(h+d*tr)+4*QMs*M*d+8*QMM*M*h*d-4*QM*T[i]
        q=(-B1-2*B2*M*d)*R+8*B2*M*d*Ric[0]+2*B1*Ric[i]-4*B2*M*(Ric[0]-sec[0][i])
        q+=(-6*B1s+4*B2s*M+8*B3*M*h)*T[i]-2*B1ss*M*(1-d)
        q-=8*B2s*M*(d*T[0]+(1-d)*h)
        q+=-8*B3*M*(2*d*h*T[0]+(1-d)*h*h)+4*B3*M*d*e2
        q+=6*B2*(T[i]**2-sum(a0*a0 for j,a0 in enumerate(H) if j!=i))
        if i==0:
            # The same expression with every occurrence of H[0] cancelled.
            t=sum(H[1:])
            q2=t*t-sum(y*y for y in H[1:])
            r0=sum(sum(row[1:]) for row in sec[1:])
            q=-(B1+2*B2*M)*r0+(-6*B1s-4*B2s*M)*t+(6*B2+4*B3*M)*q2
            z=2*(Qs+QMs*M)-4*(QM+QMM*M)*t
        vals.append(x+z+q)
    gamma=As/2-B1s*M-2*B2*M*h-B1*tr
    # On Lambda^2, the metric column is a compression by X -> xi wedge X.
    # Its squared Frobenius norm is bounded by sum_i xi_i^2 G_i^2.
    def off(i,j):
        if i==0 or j==0:
            other=sum(x for k,x in enumerate(H) if k!=i and k!=j)
            return -As/2-M*(B1s+QM)+(B1+2*B2*M)*other
        return -gamma-B1*(H[i]+H[j])
    dG=[sum(abs(off(i,j)).upper()**2 for j in range(4) if j!=i).sqrt() for i in range(4)]
    dY=[abs(v*w*(2*LM if i==0 else J)) for i in range(4)]
    mu=A/4-(1+real(3).sqrt())*abs(B1*M)
    assert mu>0 and I>0 and L>0
    cost=[g*g/mu+y*y*L for g,y in zip(dG,dY)]
    return vals,mu,dG,dY,cost
def row(p,l,h,E,acc=ACC):
    data=reflection_jet(p,l,h,E,acc)
    vals,mu,dG,dY,cost=coefficients(*data)
    tests=[lower(x) for x in vals]
    gap=min(test-upper(c) for test,c in zip(tests,cost))
    return [*tests,lower(mu),max(map(upper,dG)),max(map(upper,dY)),max(map(upper,cost)),gap]
def run(path,atlas,energy,folder,div=16,debug=False):
    target=Path(folder);target.mkdir(exist_ok=True)
    study=Analysis(path,atlas,energy)
    table=[]
    for p,E in zip(study.segs,study.E):
        rows=[]
        count=div[p.index] if isinstance(div,(list,tuple)) else div
        assert count>=1
        for i in range(count):
            l,h=Q(i,count),Q(i+1,count)
            r=row(p,l,h,E)
            if not debug:assert r[-1]>0,(p.lo,i,r)
            rows.append(r)
            table.append([p.index,*[str(t) for t in p.trange(l,h)],*map(show,r)])
        if debug:print('patch',p.index,float(p.hi),*[round(float(min(c)),5) for c in zip(*rows)],flush=True)
    names='s_0 s_1 s_2 s_3 metric_min mixed_g mixed_y cost_max schur_min'.split()
    with (target/'symbol.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['patch','lo','hi',*names]);w.writerows(table)
    metrics={k:show((max if i in (5,6,7) else min)(Q(r[i+3]) for r in table)) for i,k in enumerate(names)}
    ans=dict(cells=len(table),bounds=metrics,**metadata())
    print(json.dumps(ans),flush=True)
    (target/'elliptic.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    return ans
if __name__=='__main__':run(*sys.argv[1:5],int(sys.argv[5]) if len(sys.argv)>5 else 16,len(sys.argv)>6)

