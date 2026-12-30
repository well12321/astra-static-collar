"""Real angular windows in the verified local Taylor solutions.
All bounds in this module use rational endpoints or Arb enclosures. The
partial hodograph is inverted ONLY on its increasing side. The geodesic
estimate is paid for by weights in the distance from the earliest tip.
"""
import sys,math,json,csv
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
from flint import arb,arb_poly
from atlas import read_atlas
from algebra import real,ratup
from depth import upper,lower,cover,symmetric,show,show_pair,slength
from normal_chart import dual,disformal
from fold_bounds import Part,scale
from fold_verify import weights,D,entry_time
from model import metadata,eta,a,ell
from hodograph import alpha
import sectors as sc
if not __debug__:raise RuntimeError('Assertions required')
cuts=[10,43,81,129,195,271,377,495,629,776,929,1093,1269,1454,1645,
      1835,2025,2215,2405,2595,2785,2975,3142]
D0=Q('.005232')
Tupper=Q('2.550431368')
Tlower=Q('2.550430592')
if sc.second:
    Tupper=Q('2.488577758')
    Tlower=Q('2.488577032')
    D0=Q('.004578')
assert Tupper-entry_time()<D0
def window(i):
    return Q(cuts[i]-1,1000),Q(cuts[i+1]+1,1000)
def band(x):
    assert all(v.is_finite() for v in x)
    return cover(min(v.lower() for v in x),max(v.upper() for v in x))
def high(a):
    assert a.is_finite(),a
    return abs(a).upper()
def coeff(part,i,t,dr=False):
    z=part.polys[i]
    if dr:return arb_poly([p.derivative()(t)/real(part.h) for p in z])
    return arb_poly([p(t) for p in z])
def value(part,rec,t,dist,nu=0,dr=False):
    x=real(dist)/real(scale)
    R=rec['disk']
    e=rec['velocity'][0] if dr else rec['E']/weights[0]
    v=coeff(part,0,t,dr)
    if not nu:return v(x)+symmetric(real(e))
    assert not dr
    assert nu==1
    return v.derivative()(x)/real(scale)+symmetric(real(e/D))
# If ||p||_R+d||p'||_R<=E, the jth derivative at |x|<=w
# has 1st,2nd derivative errors at most E/d, E/(d(R-w)).
def dataset(part,rec,l,h,theta,w,full=False):
    t=cover(l,h)
    R=rec['disk'];assert w<R
    z=theta/real(scale)
    S=real(1/scale)
    err=real(1/(R-w))
    X=[];Z=[];ZZ=[];dr=[];dtheta=[]
    for i in range(16):
        e=real(rec['E']/weights[i]);v=real(rec['velocity'][i])
        p=coeff(part,i,t)
        dp=coeff(part,i,t,True)
        X.append(p(z)+symmetric(e))
        Z.append(S*p.derivative()(z)+symmetric(e/real(D)))
        ZZ.append(S**2*p.derivative().derivative()(z)+symmetric(e*err/real(D)))
        dr.append(dp(z)+symmetric(v))
        dtheta.append(S*dp.derivative()(z)+symmetric(v*err))
    assert (dr[9]+real(alpha)).contains(0)
    dr[9]=-real(alpha);dtheta[9]=real(0)
    return X,Z,ZZ,dr,dtheta
def rr_majorant(data,sens):
    # sensitivity_i bounds max over input columns j of
    # (||J_X,ij|| + ||J_Z,ij||/D)/w_j. Apply the derivative chain rule.
    X,Z,ZZ,dr,dtheta=data
    return real(sens)*sum(real(w)*max(high(v),real(D)*high(t)) for w,v,t in zip(weights,dr,dtheta))
def connection(data,epsRat,trr):
    # e=sqrt((T_*(0)-t)/D0), 0<e<1. Dual pairs (a, e^2 d_beta a).
    # Treat e as a frozen number at each point. Return e*Gamma, e^3*d_beta Gamma.
    X,Z,ZZ,dr,dtheta=data
    e=cover(0,1);ee=e*e
    ratio=cover(real(0),epsRat)
    w=Z[0];tw=dtheta[0]
    a0=real(alpha)
    # A = d_theta V_s and d_r A=0 identically.
    A=Z[9];B=Z[14]
    # E2T, E2w are e^2 times the corresponding physical beta derivatives.
    E2w=ee*ZZ[0]-w*ratio*e*tw
    ETau=e*tw-w*ratio*trr
    rho=dual(ratio,-ratio*ratio*ETau)
    wd=dual(w,E2w)
    Ad=dual(A,ee*ZZ[9])
    Bd=dual(B,ee*ZZ[14]-w*ratio*e*(tw*A+dr[0]*ZZ[9]+a0*ZZ[0]))
    # e times the coordinate Hessian of s
    z=e*Ad+a0*rho*wd
    H=[[-a0*rho,z],[z,e*(Bd-wd*Ad)-a0*rho*wd*wd]]
    v=[dual(X[9],e*H[0][1][0]),dual(X[14],e*H[1][1][0])]
    s=dual(X[4],ee*X[14]);u=dual(X[1],ee*X[11])
    ubt=ee*Z[6]-e*w*ratio*dr[6]
    b=[e*dual(X[6],ubt),e*dual(X[11],ee*Z[11]-w*ubt)]
    E=(2*u).exp()
    M=(v[0]*v[0]+v[1]*v[1])/E
    # e^2 d_beta M is bounded on the domain used by disformal().
    L,LM,Ls=disformal(s,M)
    grad=[Ls*v[i]*e+LM*(2*(H[i][0]*v[0]+H[i][1]*v[1])/E-2*M*b[i]) for i in range(2)]
    h00=E-L*v[0]*v[0];h01=-L*v[0]*v[1];h11=E-L*v[1]*v[1]
    det=h00*h11-h01*h01
    assert det[0]>0 and h11[0]>0
    def gamma(i,j):
        def c(k):
            return (E*(int(j==k)*b[i]+int(i==k)*b[j]-int(i==j)*b[k])-L*H[i][j]*v[k]
                    -((grad[i]*v[j]+grad[j]*v[i])*v[k]-grad[k]*v[i]*v[j])/2)
        a1,b1=c(0),c(1)
        return (h11*a1-h01*b1)/det,(h00*b1-h01*a1)/det
    P,Q0=gamma(0,0);R,S=gamma(0,1);T,U=gamma(1,1)
    vals=[-Q0,P-2*S,2*R-U,T]
    return [high(v[0]) for v in vals]+[high(v[1]) for v in vals]
def lengths(data):
    X,Z,ZZ,dr,drb=data
    F=1+real(a)*X[4]+X[4]**2/2
    M=(-2*X[1]).exp()*(X[9]*X[9]+X[14]*X[14])
    T=real(eta/4)*M**2/F
    L=slength(high(T))
    assert X[5]>0 and X[2].exp()>real('.9') and X[3].exp()>real('.9')
    return [X[6],X[2].exp(),X[3].exp(),L,X[5],M]
def parameters(path,predict,i):
    c,end,n,sub=sc.config(i)
    name=sc.name(i)
    folder=Path(path)/name
    bridge=read_atlas(folder/'bridge.json')
    assert all(bridge[k]==v for k,v in metadata().items())
    assert (bridge['weights'],bridge['delta'],bridge['offset'],bridge['end'],bridge['segments'],bridge['steps'])==(weights,D,c,end,n,sub)
    recs=read_atlas(folder/'dynamics.json')
    slopes=read_atlas(folder/'disk.json')
    assert len(slopes)==len(recs)==n*sub
    for j,rec in enumerate(recs):
        assert rec['disk']==slopes[j]['enddisk']
        rec['sensitivity']=slopes[j]['sensitivity']
    parts=[Part(Path(predict)/name,j,False) for j in range(n)]
    return c,end,n,sub,bridge,recs,parts
def endpoint_tests(parts,recs,c,l,h,n=12):
    p=parts[-1]
    table=[]
    for k in range(n):
        a,b=l+(h-l)*Q(k,n),l+(h-l)*Q(k+1,n)
        t=value(p,recs[-1],real(1),cover(a-c,b-c))
        table.append(t)
    return band(table)
def individual(path,predict,i,probe=False):
    c,end,n,sub,bridge,recs,parts=parameters(path,predict,i)
    l,h=window(i)
    w=max(c-l,h-c)
    r=bridge['radius']
    assert w<r,(i,float(w),float(r))
    tmax=endpoint_tests(parts,recs,c,l,h,24)
    assert tmax>real(Tupper),('end',i,float(l),tmax)
    results=[]
    def one(p,rec,a,b,lo,hi,nest=0):
        theta=cover(lo-c,hi-c)
        data=dataset(p,rec,a,b,theta,w)
        X,Z,ZZ,dr,dtheta=data
        if dr[0]>0:
            x=max(real(0),(real(Tupper)-X[0]).upper())
            ratio=(x/real(D0)).sqrt()/dr[0].lower() if x>0 else real(0)
            if ratio<250 or nest>=7:
                if not probe:
                    trr=symmetric(rr_majorant(data,rec['sensitivity'][0]))
                    coef=connection(data,ratio.upper(),trr)
                    geom=lengths(data)
                    from angular_cost import late
                    coef.append(late(data,ratio.upper(),l))
                else:trr=real(0);coef=geom=[]
                results.append([dr[0],ratio,high(trr),*geom,*coef])
                return
        assert nest<11,('time',i,a,b,lo,hi,dr[0],X[0])
        if nest%3!=2:
            m=(a+b)/2
            one(p,rec,a,m,lo,hi,nest+1)
            one(p,rec,m,b,lo,hi,nest+1)
        else:
            k=(lo+hi)/2
            one(p,rec,a,b,lo,k,nest+1)
            one(p,rec,a,b,k,hi,nest+1)
    for rec in recs:one(parts[rec['i']],rec,rec['l'],rec['r'],l,h)
    vals=[band(row) for row in zip(*results)]
    print('checked',i,'n',len(results),'beta',float(l),float(h),'disk',round(float(r),4),'end',round(float(tmax.lower()),9),
          'tr',format(float(vals[0].lower()),'.3g'),'ratio',round(float(vals[1].upper()),1),
          'rr',round(float(vals[2].upper()),3),'C',*[round(float(v.upper()),3) for v in vals[9:]],flush=True)
    return l,h,tmax,vals,len(results)


def rr_enclosure(data):
    # Full differentiation on a real box, *including* odd components.
    from algebra import Ball
    from fold_bounds import solve
    from tip_extension import ar
    X,Z,ZZ,dr,dtheta=data
    Ball.configure(0,Q(1),Q(0),144)
    J,imp=solve(list(map(Ball.const,X)),list(map(Ball.const,Z)))
    return sum(ar(q)*z for q,z in zip(J[0],dr+dtheta))
def center(fold,predict):
    # The base proof covers 0 <= r <= 1. Restrict it to r <= 45/48.
    folder=Path(fold)
    weights[:]=list(map(Q,sc.wc[0].split()))
    bridge=read_atlas(folder/'bridge.json')
    main=read_atlas(folder/'limit.json')
    assert all(bridge[k]==main[k]==v for k,v in metadata().items())
    assert (bridge['weights'],bridge['delta'])==(weights,D)
    assert Tlower<main['tip']['T'][0]<=main['tip']['T'][1]<Tupper
    records=read_atlas(folder/'dynamics.json')
    slopes=read_atlas(folder/'disk.json')
    parts=[Part(predict,j) for j in range(8)]
    w=Q('0.011')
    K=Q('.005')
    start,stop=40,45
    assert len(records)==len(slopes)==48
    assert records[start]['a']<main['r'][0] and records[stop-1]['b']>main['r'][1]
    rr=[];bb=[];results=[]
    def one(p,rec,a,b,index,nest=0):
        theta=cover(-w,w)
        data=dataset(p,rec,a,b,theta,w)
        X,Z,ZZ,dr,dtheta=data
        if index<start:
            assert dr[0]>0,(index,dr[0])
            # cruder ratio suffices away from the tip
            ratio=max(real(0),(real(Tupper)-X[0]).upper()).sqrt()/dr[0].lower()/real(D0).sqrt()
            trr=symmetric(rr_majorant(data,rec['sensitivity'][0]))
        else:
            if index in (start,stop-1):
                endpoint=a if index==start else b
                if (index==start and endpoint==rec['l']) or (index==stop-1 and endpoint==rec['r']):
                    v=value(p,rec,real(endpoint),theta,dr=True)
                    assert v*(1 if index==start else -1)>0,(index,endpoint,v)
            assert ZZ[0]>0,(index,'Tbb',ZZ[0])
            trr=rr_enclosure(data)
            if not trr < -real(K):
                assert nest<6,(index,'trr',trr)
                m=(a+b)/2
                one(p,rec,a,m,index,nest+1);one(p,rec,m,b,index,nest+1)
                return
            bb.append(ZZ[0]);rr.append(trr)
            # (T_r)^2 >= 2*K*(max T - T), and max T >= T_*(0)
            ratio=1/real(2*K*D0).sqrt()
        coef=connection(data,ratio.upper(),trr)
        geom=lengths(data)
        from angular_cost import late
        coef.append(late(data,ratio.upper(),0))
        results.append([dr[0],ratio,high(trr),*geom,*coef])
    for i,rec in enumerate(records[:stop]):
        assert rec['a']==Q(i,48) and rec['b']==Q(i+1,48)
        rec['sensitivity']=slopes[i]['sensitivity']
        one(parts[rec['i']],rec,rec['l'],rec['r'],i)
    vals=[band(row) for row in zip(*results)]
    print('center',band(rr),band(bb),'cells',len(results),'max_ratio',vals[1].upper(),flush=True)
    print('record',*[round(float(v.upper()),5) for v in vals],flush=True)
    return w,vals,len(results),band(rr),band(bb)

def normals(old,vals):
    # Geodesic estimates with e=sqrt((t*-t)/D0).
    # int 1/e <= 2D0, int (t*-t)/e^3 <= 2 D0^2.
    a0,a1,a2,a3,b0,b1,b2,b3=[x.upper() for x in vals[9:17]]
    beta=real(Q(1,4));h=real(D0)
    rate=a1+a2*beta+a3*beta**2
    d_v=a1+2*a2*beta+3*a3*beta**2
    d_b=b0+b1*beta+b2*beta**2+b3*beta**3
    V,W,J,shift=[real(old[k]) for k in ['speed','W_bound','J_error','angle_shift']]
    speed=(V+2*h*a0)*(2*h*rate).exp()
    jac=J+(h*W+4*h*h*d_b)*(2*h*d_v).exp()
    drift=shift+h*speed
    assert speed<beta and jac<1
    return dict(speed=show(upper(speed)),J_error=show(upper(jac)),drift=show(upper(drift)))
def coarse_length(path,regular,fold,vals):
    from depth import Analysis,cosvalue,tail
    f=Path(regular)
    study=Analysis(path,f/'atlas.json',f/'energy.csv')
    assert study.end==entry_time()
    p=study.segs[-1]
    v=[x(real(1)) for x in p.polys['u']]
    assert v[1]+tail(v,2,2)<0
    u=cosvalue(v)-real(study.end)-real(study.E[-1]*study.end**4/3)
    V=vals[3];L=vals[6]
    assert V<0 and L>0
    info=read_atlas(Path(fold)/'limit.json')
    first=read_atlas(f/'result.json')
    dt=real(info['tip']['T'][0]-entry_time())
    m=V.lower()
    add=u.exp()*((dt*m).exp()-1)/m/L.upper()
    lower_sum=real(first['end_length'][0])+add
    assert lower_sum>real(Q('.90068') if sc.second else Q('.90559'))
    return [show(lower(lower_sum)),show(info['proper_length'][1])]
def run(predict,path,foldpred,fold,deep_pred,deep,folder):
    w,vals0,n,rr,bb=center(fold,foldpred)
    out=Path(folder);out.mkdir(exist_ok=True,parents=True)
    current=w
    total=[vals0]
    steps=n;table=[]
    for i in range(len(sc.entries)):
        l,h,tmax,vals,count=individual(path,predict,i)
        assert 0<l<current<h and tmax>real(Tupper)
        current=h
        total.append(vals)
        steps+=count
        table.append([sc.name(i),str(l),str(h),show(lower(tmax)),show(lower(vals[0])),show(upper(vals[1])),count])
    assert real(current)>arb.pi()
    vals=[band(seq) for seq in zip(*total)]
    labels='Tr eps_over_Tr Trr_abs ut N exp_p L Y M C0 C1 C2 C3 dC0 dC1 dC2 dC3 derivative_cost'.split()
    assert len(vals)==len(labels)
    if sc.second:assert vals[7]*real(ell)<1
    old=read_atlas(Path(deep)/'geodesics.json')
    assert all(old[k]==v for k,v in metadata().items())
    ans=dict(**metadata(),entry=str(entry_time()),main_radius=str(w),main_rr=show_pair(rr),main_bb=show_pair(bb),
             cells=steps,wings=len(sc.entries),bounds={k:(show_pair(x) if k in ['Tr','ut','N','exp_p','Y','M'] else show(upper(x))) for k,x in zip(labels,vals)},
             normal=normals(old,vals),distance=coarse_length(deep_pred,deep,fold,vals))
    from angular_cost import early,combine
    J=real(Q(ans['normal']['J_error']))
    gain,rows=early(deep_pred,deep,J)
    loss,gap=combine(gain,vals[-1].upper(),J)
    ans['cost']=dict(gain=show(lower(gain)),loss=show(upper(loss)),gap=show(lower(gap)))
    with (out/'initial_cost.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        wri=csv.writer(fd)
        wri.writerow('patch lo hi u_coef_lower T_cost_upper length_coef_lower running_lower'.split())
        wri.writerows(rows)
    with (out/'windows.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        p=csv.writer(fd)
        p.writerow('sector beta_min beta_max end_t_lower Tr_lower eps_Tr_upper cells'.split())
        p.writerows(table)
    (out/'whole.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    print(json.dumps(ans,indent=1))
    return ans
if __name__=='__main__':run(*sys.argv[1:])
