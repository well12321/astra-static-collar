"""Exclusion of closed minimal surfaces, independent of their shape.
Rechecks the trace of the physical second fundamental form from input
certificates. Two formulas for the meridional principal curvature are tested.
This is a separate module to run in a clean process for each parameter set.
"""
from pathlib import Path
from fractions import Fraction as Q
import json,sys,csv
if not __debug__:raise RuntimeError("Use assertions.")
from model import metadata,ir,ell,parse,CASE
import atlas
second=parse(CASE)==parse('20,.01,.9,64/81')
assert second or CASE=='base'
if second:
    atlas.DELTA=Q(1,100)
    atlas.ACC=Q('0.00005')
    atlas.STOCK=Q('2e-9')
    atlas.OMEGA=[1,1,1,5,1]
from atlas import read_atlas
from depth import real,Analysis,cover,upper,lower,angular,tail,show,show_pair,symmetric
from normal_chart import data,dual,disformal,polys
import panorama as pa
from fold_bounds import Part
from fold_verify import weights,entry_time,D as delta
from hodograph import alpha
import sectors as sc
from flint import arb
def variation(u,ut,ub,pt,pb,v,b,s,sttbb,stb,sbb):
    # v=s_t, b=s_beta. sttbb means s_tt*(s_beta)^2, finite even at a simple fold.
    # Positive normal points to increasing t. H is div(n) = sum of both curvatures.
    E=(2*u).exp()
    M=(v*v+b*b)/E
    d,dm,ds=[z[0] for z in disformal(dual(s),dual(M))]
    e=E-d*v*v;f=-d*v*b;g=E-d*b*b
    h=e*g-f*f
    assert g>0 and h>0
    q=f/g
    beta=ds*b+dm*(2*(v*stb+b*sbb)/E-2*M*ub)
    tbb=ds*v*b*b+dm*(2*(v*sttbb+b*b*b*stb)/E-2*M*ut*b*b)
    # Delta = d_t(g)/2 - d_beta(f) + (f/g)*d_beta(g)/2.
    delta1=E*ut+d*v*sbb+beta*v*b-tbb/2+q*(E*ub-beta*b*b/2-d*b*sbb)
    slope=(g/h).sqrt()
    kb=slope*delta1/g
    kp=slope*(pt-q*pb)
    # Independent evaluation of the same contraction via the lower connection.
    gb=2*E*ub-beta*b*b-2*d*b*sbb
    gt=2*E*ut-tbb-2*d*b*stb
    fb=-beta*v*b-d*(stb*b+v*sbb)
    gamma=(g*(fb-gt/2)-f*gb/2)/h
    alt=-gamma/slope/g
    a=kb+kp
    c=alt+kp
    assert kb.overlaps(alt) and a.overlaps(c)
    assert a<0 and c<0,(a,c,kb,kp,d,dm,ds,v,b,sbb,stb,sttbb,ut,ub,beta,tbb)
    return [a,kb,kp,slope,c]
def hull(rows):
    return list(map(pa.band,zip(*rows)))
def hdr(name,start,end,n,rows):
    return [name,str(start),str(end),n,*[x for a in hull(rows) for x in show_pair(a)]]
def early(pred,report):
    at=read_atlas(report/'atlas.json')
    assert all(at[k]==v for k,v in metadata().items())
    assert at['delta']==atlas.DELTA and min(at['weights'])>=1
    q=Analysis(pred,report/'atlas.json',report/'energy.csv')
    assert q.end==entry_time() and at['terminal']>0
    n=24;rows=[];out=[]
    for pc,e in zip(q.segs,q.E):
        slabs=[]
        for j in range(n):
            l,r=Q(j,n),Q(j+1,n)
            U=data(pc,l,r,e,at['terminal'])
            u,du,s,v,G=U
            x=cover(l,r)
            t=cover(*pc.trange(l,r))
            val=lambda k:[f(x) for f in pc.polys[k]]
            err=real(e*pc.trange(l,r)[1]**3)
            c=real(ir)*(-t).exp()
            flat=symmetric(c/(1-c))
            pt=angular(val('pt'))+symmetric(err)+flat
            pb=symmetric(2*tail(val('p'),1)+err)+flat
            dt,db=[a[0] for a in du]
            v0,v1=[a[0] for a in v]
            ans=variation(u[0],dt,db,pt,pb,v0,v1,s[0],G[0][0][0]*v1*v1,G[0][1][0],G[1][1][0])
            # Also use the old, fully general physical connection from the normal code.
            cc,h,_,_,_=polys(U,True)
            alt=-cc[2][0][0]/(ans[3]*h[2][0])
            assert ans[1].overlaps(alt)
            assert alt+ans[2]<0
            slabs.append(ans)
        rows+=slabs
        out.append(hdr('early_'+str(pc.index),pc.lo,pc.hi,n,slabs))
    return hull(rows),len(rows),out
def box(data,ratio_w=None,ratio_b=None):
    X,Z,ZZ,dr,dtheta=data
    t,u,n,p,s,Y=X[:6]
    ut,nt,pt,v,yt=X[6:11]
    ub,nb,pb,b,yb=X[11:]
    if ratio_w is None:
        assert dr[0]>0
        ratio_w=Z[0]/dr[0]
        ratio_b=b/dr[0]
    assert ratio_b is not None
    stb=Z[9]+real(alpha)*ratio_w
    sbb=Z[14]-Z[0]*stb
    sttbb=-real(alpha)*b*ratio_b
    H=variation(u,ut,ub,pt,pb,v,b,s,sttbb,stb,sbb)
    # Area of a t-leaf divided by the area 4*pi**2*R of the initial torus.
    M=(-2*u).exp()*(v*v+b*b)
    d=disformal(dual(s),dual(M))[0][0]
    return H+[(p).exp()*((2*u).exp()-d*b*b).sqrt()]
def late(pred,report,centerpred,center,wingpred,wing,summary):
    assert all(summary[k]==v for k,v in metadata().items())
    assert summary['entry']==entry_time()
    assert summary['main_radius']==Q('0.011')
    assert summary['main_rr'][1]<-Q('.005')
    assert summary['main_bb'][0]>Q('.037')
    # At fixed r in the central end box, T_theta and B_s vanish at theta=0.
    # For t<t* there, T_r^2 >= 2*kappa*(Sigma-t) >= kappa*c*theta^2.
    factor=1/real(Q('.005')*Q('.037')).sqrt()
    weights[:]=list(map(Q,sc.wc[0].split()))
    bridge=read_atlas(center/'bridge.json')
    assert bridge['weights']==weights
    info=read_atlas(center/'dynamics.json')
    parts=[Part(centerpred,j) for j in range(8)]
    w=Q('.011');theta=cover(-w,w)
    rows=[];out=[];chunks=[]
    for j,rec in enumerate(info[:45]):
        assert (rec['a'],rec['b'])==(Q(j,48),Q(j+1,48))
        p=parts[rec['i']]
        dat=pa.dataset(p,rec,rec['l'],rec['r'],theta,w)
        if j<40:
            test=box(dat)
        else:
            X,Z,ZZ,dr,_=dat
            # Symmetric bounds apply to the increasing side below t_* only.
            assert ZZ[0]>real('.037')
            test=box(dat,symmetric(factor*abs(ZZ[0])),symmetric(factor*abs(Z[14])))
        chunks.append(test)
    assert len(chunks)==45
    rows+=chunks
    out.append(hdr('center',-w,w,len(chunks),chunks))
    end=w
    for i in range(22):
        c,stop,n,sub,bridge,records,parts=pa.parameters(wing,wingpred,i)
        l,h=pa.window(i)
        assert l<end<h
        end=h
        width=max(c-l,h-c)
        dz=cover(l-c,h-c)
        items=[]
        def use(rec,a,b,lev=0):
            dat=pa.dataset(parts[rec['i']],rec,a,b,dz,width)
            if dat[3][0]>0:
                items.append(box(dat))
                return
            assert lev<13
            mid=(a+b)/2
            use(rec,a,mid,lev+1)
            use(rec,mid,b,lev+1)
        for rec in records:use(rec,rec['l'],rec['r'])
        rows+=items
        out.append(hdr(sc.name(i),l,h,len(items),items))
    assert real(end)>arb.pi()
    return hull(rows),len(rows),out
def run(pred,store,output):
    pred=Path(pred);store=Path(store);out=Path(output)
    out.mkdir(exist_ok=True,parents=True)
    first,center,wing=('other','foldother','ringother') if second else ('deep','fold','ring')
    summary=read_atlas(store/wing/'whole.json')
    a,n,e=early(pred/first,store/first)
    print('early',*a,'n',n,flush=True)
    b,m,f=late(pred/first,store/first,pred/center,store/center,pred/wing,store/wing,summary)
    print('late',*b,'n',m,flush=True)
    names='H meridian azimuth norm_grad_t H_alt area_ratio'.split()
    result=dict(**metadata(),early=dict(cells=n,**{k:show_pair(v) for k,v in zip(names,a)}),
                late=dict(cells=m,**{k:show_pair(v) for k,v in zip(names,b)}))
    (out/'foliation.json').write_text(json.dumps(result,indent=1),encoding='utf8')
    with (out/'foliation.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        w=csv.writer(fd);w.writerow(['group','t_or_angle_left','t_or_angle_right','cells']+[k+'_'+z for k in names for z in ('lo','hi')])
        w.writerows([row+['',''] for row in e]+f)
    return result
if __name__=='__main__':run(*sys.argv[1:4])

