"""Local tidal lower bound for every timelike observer on a whole leaf.
The two meridional eigenvalues are bounded by the Rayleigh principle
using two independent coordinate directions. The third one is azimuthal.
"""
import sys,csv,json
from pathlib import Path
from fractions import Fraction as Q
from flint import arb
from normal_chart import data,polys
from depth import real,upper,lower,show,cover,symmetric,Analysis
from atlas import DELTA,ACC,read_atlas
from model import ir,metadata
if not __debug__:raise RuntimeError('Assertions required.')

def estimate(p,E,t,angle,rho):
    x=(t-p.lo)/p.h
    kappa=real(x)
    args=data(p,x,x,E,rho,angle=angle)
    G,metric,Exp,D,M=polys(args,True)
    h00,h01,h11=(q[0] for q in metric)
    det=h00*h11-h01*h01
    def series(n,j):
        return sum((a0(kappa)*(1+int(k>0))*k**j*(k*angle+j*arb.pi()/2).cos()
                    for k,a0 in enumerate(p.polys[n])),arb(0))
    d=symmetric(real(E*t**3));dd=symmetric(real(E*t**3/DELTA))
    nt=series('nt',0)+d;nb=series('n',1)+d
    ntt=series('ntt',0)+dd+symmetric(real(ACC*t*t))
    nbb=series('n',2)+dd
    ntb=series('nt',1)+dd
    c=real(ir)*(-real(t)).exp()
    pt=series('pt',0)+d-c*angle.cos()/(1+c*angle.cos())
    pb=series('p',1)+d-c*angle.sin()/(1+c*angle.cos())
    Tt=ntt+nt*nt-G[0][0][0]*nt-G[0][1][0]*nb
    Tb=nbb+nb*nb-G[2][0][0]*nt-G[2][1][0]*nb
    Ttb=ntb+nt*nb-G[1][0][0]*nt-G[1][1][0]*nb
    az=(h11*nt*pt+h00*nb*pb-h01*(nt*pb+nb*pt))/det
    return Tt/h00,Tb/h11,az,Ttb/(h00*h11).sqrt()
def run(path,atlas,energy,folder,div=64):
    study=Analysis(path,atlas,energy)
    rho=read_atlas(atlas)['records'][-1]['rhoend']
    out=Path(folder);out.mkdir(exist_ok=True)
    table=[]
    # Include explicit times before and after the ceiling in the reference case.
    for i in [14,17,19,21,22,23,24,25,26,27,len(study.segs)-1]:
        if i>=len(study.segs) or table and i==table[-1][0]:continue
        p=study.segs[i];t=p.hi
        B=[]
        for j in range(div):
            angle=arb.pi()*cover(Q(j,div),Q(j+1,div))
            r,b,az,cross=estimate(p,study.E[i],t,angle,rho)
            B.append((lower(-r),lower(b),lower(az),upper(abs(cross))))
        P=[min(x) if i<3 else max(x) for i,x in enumerate(zip(*B))]
        # Only claim this particular signature where all three tests are positive.
        lb=max(Q(0),min(P[:3]))
        table.append([i,str(t),*list(map(show,P)),show(lb)])
    with (out/'tidal.csv').open('w',encoding='utf-8-sig',newline='') as fd:
        w=csv.writer(fd)
        w.writerow('patch t negative_t_lower positive_b_lower azimuth_lower abs_mix_upper all_observers_lower'.split())
        w.writerows(table)
    ans=dict(divisions=div,**metadata())
    (out/'tidal.json').write_text(json.dumps(ans,indent=1),encoding='utf8')
    for row in table:print(*row)
    return table
if __name__=='__main__':run(*sys.argv[1:5],int(sys.argv[5]) if len(sys.argv)>5 else 64)

