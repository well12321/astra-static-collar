"""The independent comparison with ell=0.90, using a different starting leaf."""
import os,sys
os.environ['ASTRA_EARLY']='1'
import sharp_stage as sh
from pathlib import Path
from fractions import Fraction as Q
def physical(path,folder):
    import depth,normal_chart,symbol,barrier,tidal
    f=Path(folder)
    args=path,f/'atlas.json',f/'energy.csv',f
    r=depth.run(*args,64)
    assert Q(r['outside']['Y'][1])*Q(9,10)<1
    normal_chart.run(*args,16)
    symbol.run(*args,[32]*31+[96,192])
    barrier.run(*args)
    tidal.run(*args,32)
if __name__=='__main__':
    if sys.argv[1]=='generate':
        from predict import run
        run(sys.argv[2],128,29,9,sh.times())
    else:
        sh.run(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 3)
        physical(sys.argv[1],sys.argv[2])

