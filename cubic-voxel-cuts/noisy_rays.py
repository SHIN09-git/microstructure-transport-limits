"""Finite arithmetic behind the all-direction line-discrepancy arguments."""
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
from collections import Counter
from check10 import material
from rays import small


def mask_law():
    law = [(1, 1), (-1, 0), (0, -1)]
    assert sum(v for v, _ in law) == sum(v for _, v in law) == 0
    for order in range(3, 9):
        assert [x**(order-1)*y for x, y in law] == [1, 0, 0]
        assert [y**(order-1)*x for x, y in law] == [1, 0, 0]
    # Complete count for the first eight independent paired blocks.
    hist = Counter(sum(pair == (1, 1) for pair in row) for row in product(law, repeat=8))
    assert all(hist[i] == comb(8, i)*2**(8-i) for i in range(9))
    print("Paired multiplier counts for eight blocks:", sorted(hist.items()))


def pixel_bound():
    # At the optimum t=sin(pi/4), the arcsine term cancels.
    scale = 10**16
    sq = isqrt(2*scale**2)
    c1 = 1-F(sq+1, 2*scale)
    c2 = 1-F(sq, 2*scale)
    assert F(292893, 10**6) < c1 < c2 < F(292894, 10**6)
    print("One-voxel L-infinity constant between 0.292893 and 0.292894.")
    # Check the integral splitting against exact rational Pythagorean parameters.
    for v in (F(1, 5), F(1, 3), F(1, 2)):
        t = 2*v/(1+v*v)
        s = (1-v*v)/(1+v*v)
        assert 1-t*t == s*s
        assert (1-s)/t == v and (1/s-1)/t**2 == 1/(s*(1+s))
    a, b = material("iso10")
    assert a ^ b == small().keys()
    assert F(len(a ^ b), 1000) == F(24, 125)
    # pi < 22/7; elementary rational bound for the RMS certificate.
    lower_sq = F(7, 11)**6 * F(24, 125) * F(4, 7) / 10
    assert lower_sq > F(26, 1000)**2
    print("iso10 angular mean squared detector norm has square root > 0.026 in unit-cube coordinates.")


def samples():
    # A rational chord parallel to (2,1,0), using x as integration variable.
    a, b = material("iso10")
    def value(s):
        return sum(int((i, (i+5)//2, 4) in a) - int((i, (i+5)//2, 4) in b)
                   for i in range(10) if (i+s) < 10)
    assert {value(F(j, 40)) for j in range(40)} == {4}
    # Straight-line strings at all integer and half-integer slopes/intercepts.
    # This checks only this sample grid, not a continuum search.
    def seq(m, t, length):
        return tuple(max(-1, min(length, (m*i+t)//2)) for i in range(length))
    for L in range(1, 31):
        seqs = {seq(m, t, L) for m in range(-2, 3) for t in range(-3*L, 5*L)}
        assert len(seqs) <= 1+2*(L*(L+1))**2
    print("Sampled floor sequences and the 10-voxel oblique chord checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    mask_law()
    pixel_bound()
    samples()
