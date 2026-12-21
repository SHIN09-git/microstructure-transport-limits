"""Exact checks of the reference FCC spacing and zero-frequency Robin scales."""
from fractions import Fraction as F
r=F(7,20); ann=F(201,200)
assert (2*r*ann)**2<F(1,2)
assert F(16,3)*F(31415,10000)*r**3>F(71,100)
# Use pi<22/7: the cylinder area fraction is <.015.
assert 30*6*F(22,7)*F(1,200)**2<F(15,1000)
def tau(eps,b,D=F(1)):return D*eps*b/(1+b)
for M in (100,1000,10000,100000):
    eps=F(1,M)
    assert tau(eps,eps)/(eps*eps)==1/(1+eps)
    assert tau(eps,F(1))/eps==F(1,2)
    assert tau(eps,1/eps)/eps==1/(1+eps)
    assert eps**3/tau(eps,eps)==eps*(1+eps)
print("FCC skeleton >.71 solid before reserves; disjoint scaled extension annuli")
print("zero-frequency monopole / (D eps) = b/(1+b)")
print("fixed surface reactivity exponent 16; fixed positive Biot number exponent 8 for eight encounters")
