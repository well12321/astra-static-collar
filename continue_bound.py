"""Accumulate from t=0 the a posteriori inequalities. The interval
geometry is certified separately. Run atlas.py and defect.py first.
"""
from pathlib import Path
from fractions import Fraction as Q
from flint import arb,arb_poly,ctx
from patch import Patch
from model import metadata
from atlas import read_atlas,DELTA,STOCK,ACC,OMEGA
from algebra import real,ratup
from functools import lru_cache
import sys,json,csv,time
if not __debug__:raise RuntimeError('Keep assertions enabled.')

def value_arrays(p,position):
    # Even Laurent, indexed from -K to K. Exact dyadic input
    # polynomials evaluated by ball arithmetic. Angle products are full.
    def endpoint(name):
        vals=[s(real(position)) for s in p.polys[name]]
        return arb_poly(vals[:0:-1]+vals)
    w=endpoint('w');v=endpoint('wt')
    return [(endpoint(n),endpoint(n+'t'),p.K) for n in 'unps']+[(w*w,2*v*w,2*p.K)]
def jumps(p,q,R,beta,omega,d):
    assert p.hi==q.lo and p.K==q.K
    n0=value_arrays(p,1);n1=value_arrays(q,0)
    a=real(q.lo);cost=arb(0)
    for (x,v,k),(y,w,k1),z in zip(n0,n1,omega):
        assert k==k1
        dx=x-y;dv=v-w
        for h in range(k+1):
            cost+=z*(1+int(h>0))*real(R)**h*(1+real(d)*h)*(abs(dv[k+h])+(real(beta)*h+3/a)*abs(dx[k+h]))
    return ratup(cost/a**3,10**28)
def verify(path,atlas,folder,dest,live=True):
    start=time.perf_counter()
    data=read_atlas(atlas)
    assert all(data[k]==v for k,v in metadata().items())
    omega=data['weights'];d=data['delta']
    rows=data['records']
    assert (omega,d,data['stock'],data['acc'])==(OMEGA,DELTA,STOCK,ACC)
    assert rows[0]['a']==0 and rows[0]['segment']==0
    E=Q(0);prior=Q(1);left=None;seg=-1
    results=[]
    for u in rows:
        i=u['segment'];j=u['ileft'];t1,t2=u['a'],u['b'];h=t2-t1
        assert h>0 and u['beta']>=1 and u['lam']>=u['beta']
        assert u['rhobegin']-u['rhoend']>=h*u['lam'] and u['rhoend']>0
        assert real(u['R'])>=real(u['rho']).exp() and u['rho']>=u['rhobegin']
        if left:
            assert t1==left['b'] and u['rhobegin']==left['rhoend']
        ds=Q(0)
        if i!=seg:
            assert i==seg+1 and j==0
            seg=i
            p=Patch(path,i)
            fx=read_atlas(Path(folder)/('defect%02d.json'%i))
            assert fx['index']==i and all(fx[k]==v for k,v in metadata().items())
            if i:ds=jumps(old,p,u['R'],u['beta'],omega,d)
            old=p
        assert p.trange(u['ileft'],u['iright'])==(t1,t2)
        assert fx['weight']>=u['R']
        scale=max(Q(1),u['beta']/prior)
        E=E*scale+ds
        # In the first patch, the residual terms through t^2 vanish
        # exactly. The estimate uses x^3 times the full l1 norm.
        norm_t=p.hi if not p.lo else t1
        F=sum(v*z for v,z in zip(fx['defect'],u['gain']))/norm_t**3
        Enew=ratup(real(E+h*F)*real(u['growth']*h).exp(),10**27)
        # t^-2 times the unweighted Laplacian error.
        acc=ratup(t2*F+u['acc']*STOCK,10**25)
        assert acc<ACC,(i,'Laplacian error',float(acc))
        assert Enew<STOCK,(i,'state error',float(Enew),float(F),float(ds))
        row=[i,t1,t2,u['rhobegin'],u['rhoend'],u['beta'],u['lam'],u['growth'],u['B'],u['normal_factor'],u['small'],ds,F, u['elliptic_loss'], Enew,acc]
        results.append(row)
        if live and u['iright']==1:print(i,'jump %.4g forcing %.4g E %.6g acc %.4g'%(ds,F,Enew,acc),flush=True)
        E=Enew;later=u['beta'];prior=later;left=u
    assert rows[-1]['iright']==1
    print('bound',len(rows),'pieces',len(set(r[0] for r in results)),'patches',
           'E max',float(max(r[-2] for r in results)),'acc max',float(max(r[-1] for r in results)),
           'sec',round(time.perf_counter()-start,2),flush=True)
    if dest:
        with Path(dest).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.writer(f);w.writerow('patch left right strip_left strip_right beta rate growth normal_ss normal_gain T_upper jump forcing elliptic_loss energy_upper lap_budget'.split());w.writerows(results)
    return results
if __name__=='__main__':verify(*sys.argv[1:])

