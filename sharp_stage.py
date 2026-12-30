"""Separate application of the same Fourier theorem with wider terminal
strip for the hodograph. Use as a separate Python entry point, not imported
by a default validation. On Windows child processes inherit these settings.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys,os
EARLY=os.environ.get('ASTRA_EARLY','0')=='1'
os.environ['ASTRA_MODEL']='20,.01,.90,64/81' if EARLY else 'base'
os.environ['ASTRA_FORM']='short'
import atlas
atlas.DELTA=Q(1,100)
atlas.STOCK=Q('2e-9')
atlas.ACC=Q('0.00005')
atlas.OMEGA=[1,1,1,5,1]
import parallel_check,continue_bound
from patch import Patch
from cases import grid
from fractions import Fraction as Q
def times():
    d=grid('early')+[Q(x,100000) for x in (246900,247550,248000,248400)] if EARLY else grid('deep')
    return [Q(0),Q(65,1000),Q(82,1000),Q(103,1000)]+d[1:]
def run(path,folder,workers=3):
    folder=Path(folder)
    folder.mkdir(exist_ok=True,parents=True)
    g=times()
    for i in range(len(g)-1):
        p=Patch(path,i)
        assert (p.lo,p.hi,p.K)==(g[i],g[i+1],128)
    out=folder/'atlas.json'
    assert parallel_check.defect.DELTA==atlas.DELTA
    atlas.certify(path,out,6,len(g)-1,angular=10 if EARLY else 9,terminal=Q(71,500),fine=EARLY)
    parallel_check.run(path,out,folder/'defects',workers,33,130,148)
    return continue_bound.verify(path,out,folder/'defects',folder/'energy.csv')
if __name__=='__main__':
    if sys.argv[1]=='generate':
        from predict import run as make
        make(sys.argv[2],128,29,9,times())
    else:run(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 3)

