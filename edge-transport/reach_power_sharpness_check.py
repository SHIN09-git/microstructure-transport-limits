"""Exact algebra for one admissible joint-contrast scaling."""
from fractions import Fraction as F
for d in (3,4,5):
    for exponent in (5,8,12):
        r=F(1,2**exponent)
        rho=r/4
        delta=r**d/10000
        eta=r**d
        assert (eta/r)/(r**(d-2))==r
        assert delta/rho**(d-1)==r*(4**(d-1))/10000
        print(d, r, "leak/neck scale",r,"Delta/rho^(d-1)",delta/rho**(d-1))
