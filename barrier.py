"""A necessary Ricci bound for any hypothetical regular completion.
Compute tidal eigenvalues of the physical metric separately. Coordinate t
is spatial and does not occur as a spacetime time derivative in these tests.
"""
from pathlib import Path
from fractions import Fraction as Q
from flint import arb,ctx
from depth import real,show,upper,lower,symmetric,cosvalue,Analysis,show_pair
from atlas import read_atlas,DELTA,ACC
from model import ell,ir,metadata
from normal_chart import data,polys
import csv,json,sys
if not __debug__:raise RuntimeError('Assertions required.')

def source_constant():
    z=((real(40)+real(3280).sqrt())/140).sqrt()
    c=40*z-70*z**3/3-6/z
    assert real(Q('12.63024995'))<c<real(Q('12.63024996'))
    return c

def tides(study,rho,t):
    p,x=study.locate(t)
    E=study.E[p.index]
    geom=data(p,x,x,E,rho,angle=real(0))
    C,h,ex,D,M=polys(geom)
    assert h[0][0]>0 and h[2][0]>0
    # At the outside reflection, h_tt=exp(2u)/L^2, h_tb=0.
    # C1=Gamma^t_tt - 2 Gamma^b_tb, where Gamma^b_tb=u_t.
    Gtt=C[1][0]+2*geom[1][0][0]
    Gbb=C[3][0]
    pick=lambda name:cosvalue([z(real(x)) for z in p.polys[name]])
    eps=symmetric(real(E*t**3))
    bb=symmetric(real(E*t**3/DELTA))
    nt=pick('nt')+eps;ntt=pick('ntt')+bb+symmetric(real(ACC*t*t))
    nbb=cosvalue([-k*k*z(real(x)) for k,z in enumerate(p.polys['n'])])+bb
    c=real(ir)*(-real(t)).exp()
    pt=pick('pt')-c/(1+c)+eps
    return [(ntt+nt*nt-Gtt*nt)/h[0][0],(nbb-Gbb*nt)/h[2][0],nt*pt/h[0][0]]
def local_limit(K,r):
    c=source_constant()*real(ell).sqrt()
    K=real(K);r=real(r)
    return 4/r+(3*(K+c)+6*(3*K).sqrt()/r+76/r**2).sqrt()
def run(path,atlas,energy,folder):
    study=Analysis(path,atlas,energy)
    rho=read_atlas(atlas)['records'][-1]['rhoend']
    out=Path(folder);out.mkdir(exist_ok=True)
    c=source_constant()*real(ell).sqrt()
    rows=[]
    for p in study.segs:
        t=p.hi
        m=study.point(t)
        q=real(ell)*m['Y']
        z=m['Yz']
        if q<1 and ell:
            scale=real(ell)*z/(1-q)
            cost=scale**2/3-c
            K=show(max(Q(0),lower(cost)))
            gradient=show(lower(scale))
        else:K=gradient=''
        tidal=tides(study,rho,t)
        row=[str(t),*show_pair(m['Y']),*show_pair(z),gradient,K,*[x for v in tidal for x in show_pair(v)]]
        rows.append(row)
    with (out/'barrier.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f)
        w.writerow('t Y_lo Y_hi grad_lo grad_hi log_grad_lo K_required_lo tide_z_lo tide_z_hi tide_beta_lo tide_beta_hi tide_phi_lo tide_phi_hi'.split())
        w.writerows(rows)
    ans=dict(constant=show_pair(c),example_R='0.01',example_K=1000,
             log_grad_limit=show_pair(local_limit(Q(1000),Q(1,100))),**metadata())
    (out/'barrier.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    print(ans)
    return rows
if __name__=='__main__':run(*sys.argv[1:])

