"""Rational scale budget for small fixed R then smaller r."""
from fractions import Fraction as F
N=194400+180+180
for goal in (10,25,100):
    # Illustrative unit constants; analytic comparison constants are family-specific.
    R=F(1,100*N*goal)
    r=R**3
    eta=r*r
    bad=r*r+N*R*r+eta
    assert r/bad>10*goal
    print(goal,"R",R,"scale ratio lower in unit-coefficient surrogate",r/bad)
