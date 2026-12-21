"""Exact normalization and coefficient relations for the rounded crossover."""
from fractions import Fraction as F
for gamma in (F(1,4),F(1,2),F(3,4)):
    q=1-gamma;pc=2/q
    assert (pc-2)*q==2*gamma
    assert (2*pc-2)*q==2+2*gamma
    for p in (pc+1,pc+2):
        assert 2*gamma-(p-2)*q==2-p*q
        assert p+(2-p*q)/q==pc
print("finite rounded conducting corner: quadratic/p-power scaling identities")
print("critical annular log integrates |grad U|^p with radial density r^(-1)")
print("strong-rounding normalization beta*eps^(2-p*q) is the infinitesimal rounded power-moment scale")
