"""Arb enclosures of packet moments, critical expansion and timing ratios.
The first correction is certified for the analytic limiting coefficient,
not for the finite-delay integrator. No quantum probabilities are asserted.
"""
from flint import arb,ctx
from pathlib import Path
import json,sys
ctx.dps=70
W=arb(8)
D=arb(3)
target=arb(1)/200
def A(y,j):
    s=(y,y*y/2,y**3/3)[j]
    for n,w in enumerate((-arb(3)/2,arb(3)/5,-arb(1)/10),1):
        b=2*n*arb.pi()/W
        z=b*y
        s+=w*((z.sin()/b),(1-z.cos())/(b*b),2*(z-z.sin())/(b*b*b))[j]
    return s/W
def critical(ell):
    lo=0; hi=3*10**27
    den=arb(10)**27
    while hi-lo>1:
        mid=(lo+hi)//2
        y=arb(mid)/den
        f=y+ell*A(y,1)-D
        if f>0:hi=mid
        elif f<0:lo=mid
        else:raise ArithmeticError('raise interval precision')
    l=arb(lo)/den; r=arb(hi)/den
    assert l+ell*A(l,1)<D and r+ell*A(r,1)>D
    zl=((D-r)**2+ell*A(l,2))/4
    zr=((D-l)**2+ell*A(r,2))/4
    assert zl>0 and zr>0
    return l,r,zl,zr
def bounds():
    l=arb(359490304441)/10**12
    r=arb(359490304442)/10**12
    s=critical(l); t=critical(r); a=critical(arb(1))
    assert s[3]<target<t[2]
    assert a[2]>arb('0.01319704114208') and a[3]<arb('0.01319704114209')
    leftover=D-2*target.sqrt()
    F=A(leftover,0)
    assert F>arb('0.12195057717960') and F<arb('0.12195057717962')
    return dict(ell_lower=l.str(20),ell_upper=r.str(20),z_at_lower_upper_bound=s[3].str(25),
                z_at_upper_lower_bound=t[2].str(25),z_full_lower=a[2].str(24),
                z_full_upper=a[3].str(24),label_left=leftover.str(25),fraction=F.str(25))
from flint import arb_series

def transition(ell):
    l,r,zl,zr=critical(ell)
    y=l.union(r);z=zl.union(zr);pi=arb.pi()
    pref=1+ell*A(y,0)
    alpha=4/pi*(z-target).sqrt()
    def Xi(a,drift=0):
        return (D-y)/2*(5/(6*pi)+8*a/15)+14*z/(3*pi)-pi*a*a/48-drift
    v=Xi(0);t=2*pi/(pref*v).sqrt()
    assert v>0 and Xi(alpha)>0 and Xi(-alpha)>0
    box=dict(y=y,z=z,pref=pref,slope0=v,time=t,
          astar=alpha,slope_a=Xi(alpha),slope_minus_a=Xi(-alpha))
    if ell==1:
        assert Xi(0,arb(1)/20)<0
        assert arb('0.1152759409')<alpha<arb('0.1152759411')
        assert arb('35.1261812')<t<arb('35.1261813')
        box['gap']=2*(-Xi(0,arb(1)/20)/pref).sqrt()
    return {key:value.str(23) for key,value in box.items()}

def calculate(p=12):
    if p<2 or p%2:raise ValueError('even Taylor order required')
    ctx.dps=62;ctx.cap=p+1
    D=arb(3);z=arb(1)/200
    pi=arb.pi()
    # The cosine expansion is exact on [0,8].
    coeff=[(pi*j/4,arb(w)/10) for j,w in enumerate((-15,6,-1),1)]
    def functions(point,ell):
        y=arb_series([point,1],p+1)
        moment=y*y*y/3
        for k,c in coeff:
            w=y*k
            moment+=(w-w.sin())*(2*c/k**3)
        q=((D-y)**2+ell*moment/8)/4-z
        if not q[0]>0:return None
        v=1/q
        return v,(D-y)*v*v/2
    xf=2/z.sqrt()*(2*z.sqrt()/D).atanh()
    cf=-1/(D*D/4-z)
    def certify(ell):
        # Begin with cells of width 1/64. Split according to a local
        # remainder target, and whenever q is not yet certified positive.
        ts=xf;cs=cf;cells=0;minstep=arb(8)
        stack=[(arb(2*i+1)/128,arb(1)/128) for i in range(512)]
        while stack:
            m,h=stack.pop()
            if h<arb(2)**-22:raise ArithmeticError('excessive refinement')
            all_p=functions(arb(m,h),ell)
            if all_p is not None:
                rem=[2*h**(p+1)*f[p]/(p+1) for f in all_p]
                if all(abs(v)<h*arb('1e-12') for v in rem):
                    c=functions(m,ell)
                    vals=[rem[k]+sum(2*h**(j+1)*c[k][j]/(j+1)
                                  for j in range(0,p,2)) for k in range(2)]
                    ts+=vals[0];cs-=vals[1]
                    cells+=1
                    if h*2<minstep:minstep=h*2
                    continue
            stack.extend([(m-h/2,h/2),(m+h/2,h/2)])
        assert ts>0 and cs<0 and cf<0
        ga=cs/cf;gr=ga*xf/ts
        for v in (ga,gr):assert v.rad()<arb('1e-9')
        ans={k:v.str(28) for k,v in dict(x_front=xf,x_back=ts,C_front=cf,
                 C_back=cs,G_absolute=ga,G_fractional=gr,smallest_width=minstep).items()}
        ans['cells']=cells
        return ans
    return dict(order=p,full=certify(arb(1)),half=certify(arb(1)/2))


if __name__=='__main__':
    dst=Path(sys.argv[1]);dst.mkdir(exist_ok=True,parents=True)
    result=dict(threshold=bounds(),full=transition(arb(1)),half=transition(arb(1)/2),times=calculate())
    assert '296.7172' in result['times']['full']['G_absolute']
    (dst/'packet_certificate.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(result['full'])
    print(result['half'])
