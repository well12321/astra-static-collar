"""Compute an entire enclosure, ignoring any pre-existing numeric reports.
Example:
    python -B validate.py main predictors/main reproduced/main 3
The external predictors are read as data. Their floating generation does
not need to agree across machines. All bounds are recomputed.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys,json,time
from cases import spec,grid,configure
if not __debug__:raise RuntimeError('Use default Python, no -O flags.')
def begin(name,path,out,form='short'):
    configure(name,form)
    path=Path(path);out=Path(out)
    out.mkdir(exist_ok=True,parents=True)
    from patch import Patch
    _,K,L,degree,steps,ang,terminal,D,cut,bits=spec[name]
    g=grid(name)
    for i in range(len(g)-1):
        p=Patch(path,i)
        assert (p.lo,p.hi,p.K)==(g[i],g[i+1],K),(i,p.lo,p.hi,p.K)
        assert all(len(rows[0])-1<=L+2 for rows in p.data.values())
    return path,out,g
def principal(name,path,out,g,workers):
    import atlas,parallel_check,continue_bound
    _,K,L,degree,steps,ang,terminal,D,cut,bits=spec[name]
    cert=out/'atlas.json'
    dc=out/'defects'
    atlas.certify(path,cert,steps,len(g)-1,angular=ang,terminal=Q(terminal))
    parallel_check.run(path,cert,dc,workers,D,cut,bits)
    return continue_bound.verify(path,cert,dc,out/'energy.csv')
def physical(name,path,out,g):
    import depth,normal_chart,symbol,barrier,tidal
    args=path,out/'atlas.json',out/'energy.csv',out
    r=depth.run(*args,64)
    nr=normal_chart.run(*args,16)
    sr=symbol.run(*args,32)
    bar=barrier.run(*args)
    tides=tidal.run(*args,32)
    assert Q(sr['bounds']['schur_min'])>0
    if name in ('main','deep'):
        assert Q(r['outside']['Y'][0])>1>Q(r['inside']['Y'][1])
        assert Q('0.9010394')<Q(r['ceiling']['length'][0])<=Q(r['ceiling']['length'][1])<Q('0.9010397')
        assert Q(next(x[-1] for x in tides if x[0]==25))>Q('0.67')
        assert Q(next(x[6] for x in bar if x[0]==str(Q('2.472'))))>890000
    if name in ('matter','weak','bend','wide'):
        from model import ell
        assert Q(r['outside']['Y'][0])*ell>1
    if name=='early':
        from model import ell
        assert Q(r['outside']['Y'][1])*ell<1
def main(name,path,out,workers=2,form='short'):
    a=time.perf_counter()
    path,out,g=begin(name,path,out,form)
    principal(name,path,out,g,workers)
    physical(name,path,out,g)
    print('PASS',name,form,'elapsed',round(time.perf_counter()-a,2),'s',flush=True)
if __name__=='__main__':
    main(*sys.argv[1:4],int(sys.argv[4]) if len(sys.argv)>4 else 2,sys.argv[5] if len(sys.argv)>5 else 'short')

