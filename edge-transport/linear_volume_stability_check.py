"""Exact slab check showing that the linear volume exponent cannot improve."""
from fractions import Fraction as F
for contrast in (2,1000,10**6):
    eta=F(1,contrast)
    p=F(1,2)
    k0=eta+(1-eta)*p
    h0=1/(p+(1-p)/eta)
    for delta in (F(1,64),F(1,512),F(1,4096)):
        q=p+delta
        k1=eta+(1-eta)*q
        h1=1/(q+(1-q)/eta)
        assert (k1-k0)/delta == 1-eta
        assert (k1/k0-1)/delta == 2*(1-eta)/(1+eta)
        assert h1/h0 == 1/(1-2*(1-eta)*delta/(1+eta))
    print(contrast,"relative tangential increment/Delta",2*(1-eta)/(1+eta))
