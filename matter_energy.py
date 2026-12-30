"""Frozen physical metric. Bound the negative potential in the quadratic
form of Y by the positive spatial gradient term, at EVERY angle.
Includes the endpoint with arbitrary inner trace, not a choice of flux.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys,csv,json
if not __debug__:raise RuntimeError("Use assertions.")
from model import metadata,ell,ir,parse,CASE
import atlas
second=parse(CASE)==parse('20,.01,.9,64/81')
assert second or CASE=='base'
if second:
    atlas.DELTA=Q(1,100)
    atlas.STOCK=Q('2e-9')
    atlas.ACC=Q('0.00005')
    atlas.OMEGA=[1,1,1,5,1]
from flint import arb
from depth import Analysis,real,cover,symmetric,show,lower,upper,tail,angular
from atlas import read_atlas
from panorama import entry_time,D0
def Vminus(Y):
    # Y>0 inside by the prior existence certificate. Envelope an entire cell.
    x=real(ell)*Y
    if x<real('0.1'):return real(0)
    assert x>0 and Y>0
    # 60*x-70*x^2-6=48/7-70*(x-3/7)^2.
    v=x-real(Q(3,7))
    lo=real(0) if v.contains(0) else abs(v).lower()
    return max(real(0),((real(Q(48,7))-70*lo*lo)/Y.sqrt()).upper())
def within(pred,old,ring,div=24,angles=8):
    a=read_atlas(old/'atlas.json')
    first=read_atlas(old/'result.json')
    last=read_atlas(ring/'whole.json')
    assert all(u[k]==v for k,v in metadata().items() for u in (a,first,last))
    b=last['bounds']
    assert first['ranges']['max_L']<Q('1.001') and b['L']<Q('1.001')
    assert ell*b['Y'][0]>Q('.8') and b['ut'][1]<0
    assert b['N'][0]>Q('.90') and b['N'][1]<1
    assert b['exp_p'][0]>Q('.90') and b['exp_p'][1]<1
    assert first['end']==last['entry']==entry_time()
    vals=Analysis(pred,old/'atlas.json',old/'energy.csv')
    assert vals.end==entry_time() and min(a['weights'])>=1
    polys=5
    cs=[[ (arb.pi()*k*cover(Q(j,angles),Q(j+1,angles))).cos()
          for k in range(polys+1)] for j in range(angles)]
    A=[real(0) for _ in cs];C=A.copy();T=A.copy()
    weight=[];rows=[]
    for piece,e in zip(vals.segs,vals.E):
        for j in range(div):
            l,r=Q(j,div),Q(j+1,div)
            left,right=piece.trange(l,r)
            dt=real(right-left);t=cover(left,right);x=cover(l,r)
            err=symmetric(real(e*right**4/3))
            def values(key):
                z=[f(x) for f in piece.polys[key]]
                z0=z[0]+symmetric(2*tail(z,0,polys+1))
                return [z0+2*sum(c[k]*z[k] for k in range(1,polys+1)) for c in cs]
            U,P,N,W=[values(name) for name in ('u','p','n','w')]
            c=real(ir)*(-t).exp()
            for i in range(angles):
                Y=W[i]*W[i]+err
                u=U[i]-t+err
                P0=(P[i]+err).exp()*(1+c*cs[i][1])
                lapse=(N[i]+err).exp()
                w=lapse*P0/cover(1,Q('1.001'))
                assert w>0
                weight.append(w)
                m=Vminus(Y)
                # For t in [a,b], A(t) <= A(a)+(t-a)/inf(w) on this cell.
                factor=dt*(A[i]+dt/(2*w.lower()))*w.upper()*(2*u).exp().upper()
                C[i]+=factor*m
                T[i]+=factor/(lapse.lower()*lapse.lower())
                A[i]+=dt/w.lower()
                if right==vals.end:assert u<-2
        rows.append([piece.index,str(piece.hi),*[show(upper(v)) for v in C],
                     *[show(upper(v)) for v in T]])
    # The final segment is shorter than D0, with u<-2, W<1, N>.90.
    # V'' >=0 there, and no loss is needed for C.
    lo=real(Q('.81')/Q('1.001'))
    for i in range(angles):
        T[i]+=real(D0)*(A[i]+real(D0)/(2*lo))*real(-4).exp()/real('.81')
    rows.append(['limit','tip',*[show(upper(v)) for v in C],*[show(upper(v)) for v in T]])
    c=max(upper(q) for q in C)
    d=max(upper(q) for q in T)
    assert 0<c<1 and d>0
    print('cells',len(weight),'C',show(c),'T',show(d),'gap',float((1-c)/d),flush=True)
    result=dict(**metadata(),angles=angles,steps=div,cells=len(weight),
                negative=show(c),mass=show(d),coercivity=show(1-c),
                quotient=show(lower(real((1-c)/d))),min_early_weight=show(lower(min(q.lower() for q in weight))))
    return result,rows
def run(pred,store,output):
    pred=Path(pred);store=Path(store);out=Path(output);out.mkdir(exist_ok=True,parents=True)
    first,whole=('other','ringother') if second else ('deep','ring')
    result,rows=within(pred/first,store/first,store/whole)
    (out/'matter_energy.json').write_text(json.dumps(result,indent=1),encoding='utf8')
    with (out/'matter_energy.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        w=csv.writer(fd);w.writerow(['piece','end']+[p+str(i) for p in ('C','T') for i in range(result['angles'])])
        w.writerows(rows)
if __name__=='__main__':run(*sys.argv[1:4])

