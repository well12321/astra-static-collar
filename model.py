"""Rational parameters. The paper uses base with the short equation.
Other models and the second derivation are requested explicitly, for tests.
External radius R is the azimuthal radius divided by the tube radius.
"""
from fractions import Fraction as Q
import os
CASE=os.environ.get('ASTRA_MODEL','base')
FORM=os.environ.get('ASTRA_FORM','short')
assert FORM in ('short','long')
def parse(tag):
    # R, a, ell, eta. R=0 stands for the straight limit 1/R=0.
    if tag=='base':return (Q(20),Q(1,100),Q(1),Q(64,81))
    values=tuple(Q(x) for x in tag.split(','))
    assert len(values)==4
    return values
R,a,ell,eta=parse(CASE)
assert (R>=2 or not R) and abs(a)<1 and ell>=0 and eta>=0
ir=1/R if R else Q(0)
def metadata():
    return dict(form=FORM,params=[str(x) for x in (R,a,ell,eta)])

