"""Geometric interpretation of a certified continuation, using the physical metric.
All numbers used for decisions are Fractions, integers or Arb balls.
A decimal in an output interval is rounded outwards, never to nearest.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys,csv,json,math
from flint import arb,arb_poly,ctx
from algebra import real,ratup
from patch import Patch
from model import a,eta,ell,ir,R,metadata
from atlas import DELTA,read_atlas,STOCK
if not __debug__:raise RuntimeError('Assertions required.')
SCALE=10**15

def upper(t):return ratup(t,SCALE)
def lower(t):return -upper(-t)
def show(x,places=15):
    q=Q(x)*10**places
    assert q.denominator==1
    n=q.numerator
    return ('-' if n<0 else '')+str(abs(n)//(10**places))+'.'+str(abs(n)%10**places).zfill(places)
def show_pair(t):return [show(lower(t)),show(upper(t))]
def cover(lo,hi):return real(lo).union(real(hi))
def symmetric(r):return cover(-r,r)
def cosvalue(v,sign=1):return v[0]+sum((x*(2*sign**k) for k,x in enumerate(v[1:],1)),real(0))
def tail(v,p=0,start=1):return sum((abs(v[k])*k**p for k in range(start,len(v))),real(0))
def angular(v):return v[0]+symmetric(2*tail(v))
def posupper(v):return max(real(0),v.upper())
def slength(t):
    # t upper bounds T. |r|<=1/16 from the small inverse branch.
    assert t>=0 and t<real(Q(1,1000))
    z=real(Q(1,16))
    for _ in range(5):z=t*(1+4*z)**2
    return (1+4*z).sqrt()
def primitive(p):
    """Integral in dx=(dt/h) of exp(u*(t,0)).
    Includes the linear -t piece. The omitted tail is uniform in x.
    """
    pol=cosvalue(p.polys['u'])-arb_poly([real(p.lo),real(p.h)])
    c=pol[0];x=pol-c
    norm=sum(map(abs,x),arb(0))
    assert norm<1
    y=arb_poly([1]);n=22
    for i in range(n,0,-1):y=arb_poly([1])+(y*x)*real(Q(1,i))
    err=norm.exp()*norm**(n+1)/math.factorial(n+1)
    z=y.integral()*c.exp()
    def use(lo,hi):
        return real(p.h)*(z(real(hi))-z(real(lo))+symmetric(err*c.exp())*real(hi-lo))
    return use

class Analysis:
    def __init__(self,path,atlas,csvfile):
        records=read_atlas(atlas)['records']
        assert records[-1]['rhoend']>0
        with Path(csvfile).open(encoding='utf-8-sig',newline='') as f:
            rows=list(csv.DictReader(f))
        assert len(rows)==len(records)
        n=1+int(rows[-1]['patch'])
        self.segs=[Patch(path,i) for i in range(n)]
        self.maxerr=max(Q(r['energy_upper']) for r in rows)
        assert self.maxerr<STOCK
        self.E=[max(Q(r['energy_upper']) for r in rows if int(r['patch'])==i) for i in range(n)]
        assert all(self.E[i]<=self.E[i+1] for i in range(n-1))
        self.end=self.segs[-1].hi
    def locate(self,t):
        assert Q(0)<=t<=self.end
        p=next(p for p in self.segs if p.lo<=t<=p.hi)
        return p,(t-p.lo)/p.h
    def point(self,t,sign=1):
        p,x=self.locate(t)
        E=self.E[p.index];r=symmetric(real(E*t**4/3));v=symmetric(real(E*t**3))
        v0=lambda n:cosvalue([k(real(x)) for k in p.polys[n]],sign)
        W=v0('w')
        Y=W**2+r;Yt=2*W*v0('wt')+v
        s=v0('s')+r;st=v0('st')+v
        u=v0('u')-real(t)+r
        F=1+real(a)*s+s*s/2
        z=real(eta/4)/F*(-4*u).exp()*st**4
        zhi=slength(abs(z).upper())
        zlo=(1+4*z*(1-z/3)).sqrt()
        length=u.exp()/cover(zlo,zhi)
        physical=Yt/length
        N=(v0('n')+r).exp()
        b=(1+sign*real(ir)*(-real(t)).exp())*(v0('p')+r).exp()
        dens=physical*physical/2+8*abs(Y)**(Q_real(3,2))*(1-real(ell)*Y)**2
        return dict(Y=Y,Yt=Yt,Yz=physical,N=N,s=s,azimuth_over_R=b,ds_dt=length,density=dens)
    def find(self,threshold,sign=1):
        # Rational lower and upper endpoints with verified opposite signs.
        if self.point(self.end,sign)['Y']<=real(threshold):return None
        assert self.point(self.end,sign)['Y']>real(threshold)
        def diff(z):return self.point(z,sign)['Y']-real(threshold)
        L=Q(0);H=self.end
        for k in range(75):
            m=(L+H)/2;value=diff(m)
            if value<0:L=m
            elif value>0:H=m
            else:
                a=(L+m)/2;b=(m+H)/2
                if diff(a)<0:L=a
                if diff(b)>0:H=b
                if a!=L and b!=H:break
        L=Q((L*10**12).__floor__(),10**12);H=Q((H*10**12).__ceil__(),10**12)
        assert diff(L)<0 and diff(H)>0
        return L,H
    def cells(self,marks,division,angular_from):
        cursor=Q(0)
        # Minimum possible length for ANY curve reaching a leaf of given t.
        lower_sum=real(0)
        # Upper estimate for length of the outside reflection line beta=0.
        upper_sum=real(0)
        mark_lens={}
        stats={};table=[]
        for p,E in zip(self.segs,self.E):
            assert p.lo==cursor
            integrate=primitive(p)
            knots=sorted(set([Q(i,division) for i in range(division+1)]+[(k-p.lo)/p.h for k in marks if p.lo<k<p.hi]))
            for l,h in zip(knots,knots[1:]):
                lo,hi=p.trange(l,h)
                assert lo==cursor
                coordinate=cover(l,h)
                time=cover(lo,hi)
                err=real(E*hi**4/3);vel=real(E*hi**3)
                values=lambda n:[z(coordinate) for z in p.polys[n]]
                if not p.lo:
                    w=angular(values('w0'))
                    dw=angular([arb_poly(list(pol)[1:])(coordinate)/real(p.h) for pol in p.polys['wt']])
                    f=2*w*dw-real(E)
                    assert w>0
                    ww=W=symmetric(0)
                else:
                    ww=values('w')
                    W=angular(ww)
                    assert W>0 and time>0
                    f=2*W*angular(values('wt'))/time**3-real(E)
                # f <= Y_t/t^3 for the exact field, all angles.
                assert f>0,('Y_t',lo,hi,f)
                if lo>=angular_from and not (ir==0):
                    c1=ww[1]-tail(ww,2,2)
                    # |cos(k b)-1| <= k^2 (1-cos b), also about pi.
                    gap=4*W*c1-vel/real(DELTA)
                    assert c1>0 and gap>0,(lo,gap)
                    stats['angle_gap']=min(stats.get('angle_gap',100),lower(gap))
                u=values('u');su=cosvalue(u)
                # u*(t,b)-u*(t,0) >= -loss. Handles very small harmonics.
                loss=4*posupper(u[1]+tail(u,2,2))
                # Lower bound for exp(u)/L over ALL angles, compared to exp(u*(t,0)).
                umin=su-time-loss-err
                s=values('s');st=values('st')
                stmax=abs(angular(st))+vel
                sbmax=2*tail(s,1)+vel
                FF=real(1-a*a/2)
                z=real(eta/4)/FF*(-4*umin).exp()*(stmax**2+sbmax**2)**2
                maxL=slength(abs(z).upper())
                s0=cosvalue(s)+symmetric(err);ds0=cosvalue(st)+symmetric(vel)
                F0=1+real(a)*s0+s0*s0/2
                t0=real(eta/4)*(-4*(su-time+symmetric(err))).exp()*ds0**4/F0
                minL=(1+4*t0*(1-t0/3)).sqrt()
                assert minL>0 and F0>0 and FF>0
                assert minL.lower()<=maxL.upper() and t0.lower()<=z.upper(),(lo,z,t0)
                base=integrate(l,h)
                assert base>0
                lower_sum+=base*(-loss-err).exp()/maxL
                upper_sum+=base*err.exp()/minL
                # Coarse safeguards independent of the chosen meridian.
                N=(angular(values('n'))+symmetric(err)).exp()
                b=(1+symmetric(real(ir)*(-time).exp()))*(angular(values('p'))+symmetric(err)).exp()
                for k,v in [('Yt_scaled',f),('min_lapse',N),('min_azimuth_over_R',b),('metric_factor',umin.exp()/maxL)]:
                    stats[k]=min(stats.get(k,100),lower(v))
                for k,v in [('u_shortfall',loss),('max_L',maxL),('max_T',z)]:
                    stats[k]=max(stats.get(k,0),upper(v))
                assert lower_sum.lower()<=upper_sum.upper(),(hi,lower_sum,upper_sum)
                if hi in marks:
                    mark_lens[hi]=(lower(lower_sum),upper(upper_sum))
                table.append([p.index,str(lo),str(hi),show(lower(f)),show(upper(loss)),show(upper(maxL)),show(lower(lower_sum)),show(upper(upper_sum))])
                cursor=hi
        assert cursor==self.end
        assert all(t in mark_lens for t in marks)
        return mark_lens,{k:show(v) for k,v in stats.items()},table

def Q_real(a,b):return real(Q(a,b))
def run(path,atlas,csvfile,target,division=64):
    out=Path(target);out.mkdir(exist_ok=True)
    study=Analysis(path,atlas,csvfile)
    terminal=study.end
    bounds={}
    if ell:
        for name,y in [('turn',Q(3,7)/ell),('ceiling',1/ell)]:
            r=study.find(y)
            if r:bounds[name]=r
    marks=sorted(set([t for v in bounds.values() for t in v]+[p.hi for p in study.segs]))
    # Verify strict outside maximum for all high-t leaves and inclusion of threshold bracket.
    start=next((p.lo for p in study.segs if p.lo>terminal/2),terminal)
    if 'ceiling' in bounds:
        assert bounds['ceiling'][0]>start
    lens,ranges,table=study.cells(marks,division,start)
    ans=dict(end=str(terminal),angle_start=str(start),ranges=ranges,proof_cells=len(table),**metadata())
    def pair(l,h):
        assert l<=h
        return [show(l),show(h)]
    for name,(l,h) in bounds.items():
        ans[name]=dict(t=pair(l,h),length=pair(lens[l][0],lens[h][1]),
                       y_at_lo=show_pair(study.point(l)['Y']),y_at_hi=show_pair(study.point(h)['Y']))
    ans['end_length']=pair(*lens[terminal])
    for tag,sign in (('outside',1),('inside',-1)):
        ans[tag]={k:show_pair(v) for k,v in study.point(terminal,sign).items()}
    (out/'result.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    with (out/'depth.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        w=csv.writer(fd)
        w.writerow('patch lo hi Yt_scaled_lower u_loss_upper L_upper distance_lower meridian_upper'.split())
        w.writerows(table)
    with (out/'meridians.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        w=csv.writer(fd)
        w.writerow(['t','distance_lower','meridian_upper','cos_angle']+[
            k+z for k in study.point(terminal) for z in ('_lo','_hi')])
        for t in marks:
            for sign in [1,-1]:
                w.writerow([str(t),*pair(*lens[t]),sign,*[u for v in study.point(t,sign).values() for u in show_pair(v)]])
    print(json.dumps(ans,indent=1))
    return ans
if __name__=='__main__':run(*sys.argv[1:5],int(sys.argv[5]) if len(sys.argv)>5 else 64)

