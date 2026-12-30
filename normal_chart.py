"""Check the physical inward normal chart on the entire certified collar.
Use t to parametrize the meridian geodesics. The errors of third mixed
derivatives are paid for by the remaining Fourier strip.
"""
import csv,sys,json
from fractions import Fraction as Q
from pathlib import Path
from flint import arb,arb_series,ctx
from depth import Analysis,cover,symmetric,upper,lower,show,real,angular,tail
from model import a,eta,ir,metadata
from equations import coef
from atlas import DELTA,ACC,read_atlas
if not __debug__:raise RuntimeError('Assertions required.')
NTERM=14
c=[Q(1)]+coef(NTERM)['I']
dcoef=[-sum(c[j]*c[i-j] for j in range(i+1)) for i in range(NTERM+1)]

def dual(value,tangent=0):return arb_series([value,tangent],prec=2)
def disformal(s,M):
    assert abs(M[0])<real(Q(1,100)) and abs(s[0])<real(Q(1,50))
    assert abs(s[1])+abs(M[1])<1 and abs(a)<=Q(1,10) and abs(eta)<=1
    F=1+real(a)*s+s*s/2
    C=real(a)+s
    G=real(eta/4)/F
    z=G;f=G*M*M
    D=DM=Ds=dual(real(0))
    for i in range(1,NTERM+1):
        v=z*real(dcoef[i])
        D=D+v*M;DM=DM+(2*i-1)*v;Ds=Ds-i*v*M
        z=z*f
    err=symmetric(real(Q(1,10**17)))
    rem=dual(err,err*2)
    return D+rem,DM+rem,Ds*C/F+rem
def data(p,l,h,E,rho,acc=ACC,angle=None):
    lo,hi=p.trange(l,h)
    t=cover(lo,hi);tau=cover(l,h)
    # angle=None gives the entire circle. Otherwise angle is a real interval.
    if angle is not None:
        tables=[[k**j*(k*angle+j*real(arb.pi())/2).cos() for k in range(p.K+1)] for j in range(4)]
    error=[E*hi**4/3,E*hi**3,E*hi**3/DELTA]
    def get(n,degree,ang):
        values=[s(tau) for s in p.polys[n+'t'*degree]]
        def deriv(j):
            r=error[min(2,j+degree)]
            if degree==2:r+=acc*hi**2
            if j+degree==3:r/=rho
            if angle is None:
                ans=angular(values) if j==0 else symmetric(2*tail(values,j))
            else:
                ans=(values[0] if not j else real(0))+2*sum(v*d for v,d in zip(values[1:],tables[j][1:]))
            return ans+symmetric(real(r))
        return dual(deriv(ang),deriv(ang+1))
    u=get('u',0,0)-t
    b=[get('u',1,0)-1,get('u',0,1)]
    s=get('s',0,0)
    v=[get('s',1,0),get('s',0,1)]
    z=get('s',1,1)
    H=[[get('s',2,0),z],[z,get('s',0,2)]]
    return u,b,s,v,H
def polys(fields,connection=False):
    u,b,s,v,H=fields
    E=(2*u).exp()
    M=(v[0]*v[0]+v[1]*v[1])/E
    D,DM,Ds=disformal(s,M)
    grad=[Ds*v[i]+DM*(2*(H[i][0]*v[0]+H[i][1]*v[1])/E-2*M*b[i]) for i in range(2)]
    h00=E-D*v[0]**2;h01=-D*v[0]*v[1];h11=E-D*v[1]**2
    det=h00*h11-h01*h01
    assert det[0]>0 and h11[0]>0
    def gamma(i,j):
        def c(k):
            return (E*(int(j==k)*b[i]+int(i==k)*b[j]-int(i==j)*b[k])-D*H[i][j]*v[k]
                    -((grad[i]*v[j]+grad[j]*v[i])*v[k]-grad[k]*v[i]*v[j])/2)
        u,w=c(0),c(1)
        return (h11*u-h01*w)/det,(h00*w-h01*u)/det
    P,Q0=gamma(0,0);R,S=gamma(0,1);T,U=gamma(1,1)
    if connection:return ((P,Q0),(R,S),(T,U)),(h00,h01,h11),E,D,M
    return [-Q0,P-2*S,2*R-U,T],(h00,h01,h11),E,D,M
def numbers(coeff,i):return [abs(z[i]).upper() for z in coeff]
def run(path,atlas,energy,folder,div=16):
    out=Path(folder);out.mkdir(exist_ok=True)
    study=Analysis(path,atlas,energy)
    rho=read_atlas(atlas)['records'][-1]['rhoend']
    B=Q(1,4);beta=real(B)
    V=W=J=dist=Q(0);table=[]
    for p,e in zip(study.segs,study.E):
        for k in range(div):
            t0,t1=Q(k,div),Q(k+1,div)
            lo,hi=p.trange(t0,t1)
            coeff,g,E,D,M=polys(data(p,t0,t1,e,rho))
            a0,a1,a2,a3=numbers(coeff,0)
            b0,b1,b2,b3=numbers(coeff,1)
            h=real(hi-lo)
            rate=a1+a2*beta+a3*beta**2
            d_v=a1+2*a2*beta+3*a3*beta**2
            d_b=b0+b1*beta+b2*beta**2+b3*beta**3
            V=upper((real(V)+h*a0)*(h*rate).exp())
            W=upper((real(W)+2*h*d_b)*(h*d_v).exp())
            J=upper(real(J)+h*real(W))
            dist=upper(real(dist)+h*real(V))
            assert V<B and J<1,(lo,V,J)
            table.append([p.index,str(lo),str(hi),show(upper(a0)),show(upper(rate)),show(upper(d_v)),
                          show(upper(d_b)),show(V),show(W),show(J),show(dist)])
    with (out/'geodesics.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow('patch left right zero slope_rate derivative_v derivative_b speed W J_error drift'.split())
        w.writerows(table)
    result=dict(cells=len(table),speed=show(V),J_error=show(J),W_bound=show(W),angle_shift=show(dist),**metadata())
    (out/'geodesics.json').write_text(json.dumps(result,indent=1),encoding='utf8')
    print(result,flush=True)
    return result
if __name__=='__main__':run(*sys.argv[1:5],int(sys.argv[5]) if len(sys.argv)>5 else 16)

