"""Replay exact fluctuation scales and binomial anti-concentration."""
from fractions import Fraction as F
from math import comb,isqrt
for m in (1,2):
    for k in (8,16,32):
        r=F(1,4*k*k)
        N=(k*k)**m
        sqrtN=isqrt(N)
        assert sqrtN**2==N
        gamma=F(1,1000)
        a=gamma*r*r
        b=F(4,9)*a*r**m
        # Illustrative ratio with unit bump integral and energy remainder prefactor.
        relative_remainder=(a*a/r)/(b*sqrtN)
        assert relative_remainder<=F(9,1000)
        print(m, k, "b.sqrt(N)", b*sqrtN, "unit remainder/fluctuation", relative_remainder)
for u in (64,256,1024):
    p=F(comb(u,u//2),2**u)
    assert p*isqrt(u)<1
print("exact anti-concentration checks passed")
