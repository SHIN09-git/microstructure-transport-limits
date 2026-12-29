"""Rational mixed trial envelopes. No NumPy or linear solvers needed."""

import itertools
from fractions import Fraction as F
from math import comb, isqrt


def sqrt_up(x):
    scale = 10**16
    return F(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)


def phase(x, y, left=1, right=1):
    # Triangle inequality in one phase, expressed in degree two.
    return left**2 * x, left * right * sqrt_up(x * y), right**2 * y


def times(p, q):
    m, n = len(p) - 1, len(q) - 1
    result = [F(0)] * (m + n + 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i + j] += F(comb(m, i) * comb(n, j), comb(m + n, i + j)) * a * b
    return tuple(result)


def plus(*terms):
    return tuple(sum(t) for t in zip(*terms, strict=True))


def forms(left, right):
    """Return Bernstein coefficients of c U(c), c^2 R(c) and c."""
    a, (p, q, r, s) = left
    b, (P, Q, R, S) = right
    assert 1 <= a < b and min(p, q, r, s, P, Q, R, S) > 0
    c = (a, b)
    U = plus(times(c, phase(p, P)), times((1, 1), phase(q, Q)))
    V = plus(times((1, 1), phase(r, R, a, b)), times(c, phase(s, S, a, b)))
    return U, V, c


def gap_test(left, right, threshold):
    """Sufficient polynomial for 1/R - U > threshold, of degree at most six."""
    U, V, c = forms(left, right)
    add = times(c, (threshold, threshold, threshold))
    product = times(plus(U, add), V)
    cube = times(times(c, c), c)
    return plus(times(cube, (1, 1, 1, 1)), tuple(-x for x in product))


def half(coeff):
    p = coeff
    l, r = [p[0]], [p[-1]]
    while len(p) > 1:
        p = tuple((a + b) * F(1, 2) for a, b in itertools.pairwise(p))
        l.append(p[0])
        r.append(p[-1])
    return tuple(l), tuple(reversed(r))


def certify(coeff, depth=10):
    """Count strictly positive Bernstein panels, bisecting if needed."""
    if min(coeff) > 0:
        return 1
    assert depth > 0 and min(coeff[0], coeff[-1]) > 0, tuple(map(float, coeff))
    return sum(certify(c, depth - 1) for c in half(coeff))


def value(coeff, t):
    n = len(coeff) - 1
    return sum(comb(n, i) * c * t**i * (1 - t) ** (n - i) for i, c in enumerate(coeff))


def gap(left, right, t):
    U, V, c = forms(left, right)
    x = value(c, t)
    return x * x / value(V, t) - value(U, t) / x
