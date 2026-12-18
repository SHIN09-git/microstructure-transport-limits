"""Exact laminate and formal crossover coefficient arithmetic."""
from fractions import Fraction as F
L=F(1)
caps=(F(1,3), F(1,2))
for lam in (F(0),F(1,20),F(1,2),F(5)):
    a,b=[c/2+lam/(2*L) for c in caps]
    assert 1<b/a<=F(3,2)
    print("rescaled leakage",lam,"illustrative ratio",b/a)
for n in (8,16,32,64):
    r=F(1,n)
    eta=r*r/2
    flat=1/(1-2*L*r+2*L*r/eta)
    assert flat/r<F(1,4)
    print("r",r,"flat response divided by r",flat/r)
