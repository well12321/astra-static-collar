"""Explicit case definitions and optional floating predictor construction."""
from fractions import Fraction as Q
from pathlib import Path
import os,sys
# model; number of positive angular modes, order-2, scalar degree;
# slope divisions, angular cutoff, terminal strip; defect degree, cutoff, bits.
spec={
 'main':('base',42,25,9,3,4,'0.0075',27,42,107),
 'deep':('base',72,27,10,5,6,'0.002',30,72,130),
 'bend':('15,.01,1,64/81',66,26,9,4,5,'0.006',29,66,121),
 'matter':('20,.01,.98,64/81',52,25,9,4,5,'0.0075',28,52,115),
 'weak':('20,.005,.90,64/81',54,25,9,4,5,'0.0075',28,54,115),
 'early':('20,.01,.90,64/81',46,25,9,4,5,'0.0075',28,46,113),
 'wide':('30,.0075,.95,64/81',39,25,9,4,5,'0.0075',28,39,110)
}
def grid(case):
    from predict import intervals
    arr=intervals()
    def xs(v):return [Q(x,100000) for x in v]
    more=[250300,251200,251950,252600,253100,253500,253850,254120,254350,254520]
    if case=='main':return arr
    if case=='deep':return arr+xs(more)
    if case=='bend':return arr[:27]+xs([248000])
    if case=='matter':return arr+xs([250100,250600])
    if case=='early':return arr[:26]+xs([246100])
    if case=='wide':return arr+xs([251000,252500,253800,255000])
    if case=='weak':return arr+xs([251500,253500,255000,256400,257600,258700])
    raise KeyError(case)
def configure(case,form='short'):
    assert 'equations' not in sys.modules and 'model' not in sys.modules
    os.environ['ASTRA_MODEL']=spec[case][0]
    os.environ['ASTRA_FORM']=form
def generate(case,dest):
    configure(case,'long' if case=='main' else 'short')
    import predict
    _,K,L,degree,*extra=spec[case]
    g=grid(case)
    assert all(x<y for x,y in zip(g,g[1:])),g
    predict.run(dest,K,L,degree,g)
if __name__=='__main__':generate(sys.argv[1],sys.argv[2])

