"""Additional tests at the fold of the exterior reflection curve.
The angular derivative of the transverse Hessian and the first derivatives
of the implicit vector field give a necessary modulus for a proposed weaker
extension. These are conditional coordinate statements in the fixed gauge.
The physical tidal and volume divergence tests have invariant content.
"""
from fractions import Fraction as Q
from pathlib import Path
from flint import arb
import sys,json
from algebra import real,Ball
from depth import show,show_pair,upper,lower,cover,symmetric
from fold_bounds import Part,solve
from fold_tip import state,bound,second
from fold_verify import read_atlas,entry_time
from model import ell,metadata
if not __debug__:raise RuntimeError("Use default Python with assertions.")
def ar(v):return real(Q(v.constant_part(),v.S))+symmetric(real(Q(v.r,v.S)))
def details(data):
    X,Z,ZZ,rate=data
    p=bound(data)
    tt=second(data)
    assert tt<0 and p['tide']>0 and ZZ[0]>0
    Ball.configure(0,Q(1),Q(0),150)
    J,q=solve(list(map(Ball.const,X)),list(map(Ball.const,Z)))
    F=rate[6:11]
    # Along the reflection curve only U,V and C=B_theta are inputs.
    # a = d(T_r)/dV . dV/dr,  d = ||d(T_r)/dC||_1.
    m=list(map(ar,J[0]))
    assert all(m[i].contains(0) for i in [0])
    d=sum(map(abs,m[-5:]))
    a=sum(x*y for x,y in zip(m[6:11],F))
    b=sum(x*y for x,y in zip(m[-5:],F))
    # At the zero, (B_theta)_r = -T_thetatheta V_r and U_r=0.
    assert (tt-a+b*ZZ[0]).contains(0)
    assert a<0 and d>0 and b>0
    ratio=(-8*a).sqrt()/d
    maxv=max(abs(x).upper() for x in F)
    incoming=ZZ[0]*maxv*(-2/tt).sqrt()
    assert ratio>incoming
    h=p['conformal']
    tide=p['tide']*(h/(-2*tt)).sqrt()
    ygrad=X[10]/h
    density=ygrad**2/2+8*X[5]*X[5].sqrt()*(1-real(ell)*X[5])**2
    return dict(Tbb=ZZ[0],a=a,b=b,d=d,min_required=ratio,measured_in_upper=incoming,
                tide_limit=tide,Yz=ygrad,density=density,kappa_min=-a/b)
def run(predict,cert,division=32):
    out=Path(cert)
    parts={i:Part(predict,i) for i in range(8)}
    main=read_atlas(out/'limit.json')
    assert all(main[k]==v for k,v in metadata().items())
    entries=read_atlas(out/'dynamics.json')
    assert len(entries)*division==main['subcells']
    lo,hi=main['r']
    rows=[];ys=[];pos=Q(0);last=None
    for rec in entries:
        p=parts[rec['i']]
        for k in range(division):
            l=rec['l']+(rec['r']-rec['l'])*Q(k,division)
            r=rec['l']+(rec['r']-rec['l'])*Q(k+1,division)
            a,b=p.trange(l,r)
            assert pos==a
            pos=b
            if a>=hi:continue
            data=state(p,rec,l,r)
            ys.append(data[0][5]*real(ell))
            if b>lo:
                assert lo<=a<b<=hi
                assert data[3][0].contains(0)
                rows.append(details(data))
    assert pos==1 and len(rows)==main['tip_cells']
    def band(seq):return cover(min(x.lower() for x in seq),max(x.upper() for x in seq))
    mat=band(ys)
    if ell==Q(9,10):assert mat<1
    else:assert mat>1
    res={k:band([r[k] for r in rows]) for k in rows[0]}
    assert res['min_required']>res['measured_in_upper']
    ans=dict(**metadata(),entry=str(entry_time()),cells=len(rows),ellY_through_patch=show_pair(mat),
            values={k:show_pair(v) for k,v in res.items()},
            lower_ratio=show(lower(res['min_required']/res['measured_in_upper'])))
    print(json.dumps(ans,indent=1))
    (out/'extension.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    return ans
if __name__=='__main__':run(*sys.argv[1:3],int(sys.argv[3]) if len(sys.argv)>3 else 32)

