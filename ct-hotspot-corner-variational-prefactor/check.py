"""Exact consistency of corner-prefactor, rounding and load exponents."""
from fractions import Fraction as F
for gamma in (F(1,4),F(3,5),F(4,5)):
    q=1-gamma;pc=2/q
    for p in (pc+F(1,2),pc+2,2*pc):
        alpha=2*gamma/((p-2)*q)
        assert 0<alpha<1
        assert (p-2)*q + 2-p*q == 2*gamma
        assert 2+2*gamma/q==pc
        assert p+(2-p*q)/q==pc
print("quadratic and p-power terms have the same corner rescaling")
print("both optimal prefactor terms scale with amplitude exponent 2/(1-gamma), independently of p")
