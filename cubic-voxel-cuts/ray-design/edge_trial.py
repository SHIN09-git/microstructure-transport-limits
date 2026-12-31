"""Square flags around a unit alternating edge. Exact powers and angular polynomials."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
from typing import NamedTuple

# h'(t) approximates t/(1+t^2) in the span t,t^3,t^5.
DH = (F(1437, 1472), F(-561, 736), F(429, 1472))
A = 1 - sum(c / (2 * i + 3) for i, c in enumerate(DH))
assert A == F(2529, 3220)
H = {2 * i + 2: c / (2 * i + 2) for i, c in enumerate(DH)}
G = {1: 1 / A, **{2 * i + 3: -c / (A * (2 * i + 3)) for i, c in enumerate(DH)}}
assert sum(G.values()) == 1
# Use angular monomials (power of r, power of t, coefficient).
Z = ((1, 1, F(1)),)
P = ((1, 0, F(1)), (1, 1, -F(1)))


def profiles(eps):
    assert isinstance(eps, F) and eps > 0
    alpha = eps / A
    h = [(alpha, 0, F(1))]
    low = [(alpha, 0, F(1)), (1, 1, -F(1))]
    for i, x in H.items():
        h.extend(((alpha, i, alpha * x), (1, i, -alpha * x)))
    for j, y in G.items():
        low.extend(((alpha, j, -y), (1, j, y)))
    return h, low


def form(u, v, axial=True):
    """Integral of gradients, after dividing out the length of the half edge."""
    value = F(0)
    for (a, i, w), (b, j, z) in product(u, v):
        a, b = F(a), F(b)
        k = i + j
        t = (a - i) * (b - j) / (k + 1)
        if i * j:
            t += F(i * j, k - 1)
        value += w * z * t / (a + b)
        if axial:
            value += w * z * a * b / ((a + b + 2) * (k + 1))
    return value


class Rates(NamedTuple):
    dual: F  # core resistance times eps
    primal: F  # paired potential cost divided by eps
    cross: F  # low-sector cross term with Z divided by eps
    low: F  # Z cost divided by eps
    bulk: F  # regular low cells multiply eps


@cache
def rates(eps):
    h, low = profiles(eps)
    return Rates(
        eps * form(low, low, False) + form(h, h, False) / eps,
        eps * form(low, low) + form(h, h) / eps,
        eps * form(low, Z),
        eps * form(Z, Z),
        eps,
    )


@cache
def regular():
    return form(P, P), form(P, Z), form(Z, Z)


def denominator(eps):
    alpha = eps / A
    return (1 + alpha) * (3 + alpha)


def bernstein(fn, right, degree=6):
    """Coefficients on [0,right] for a polynomial of known degree bound."""
    from edge_limit import solve

    sample = [F(i, degree + 1) for i in range(1, degree + 2)]

    def row(t):
        return [
            comb(degree, j) * t**j * (1 - t) ** (degree - j) for j in range(degree + 1)
        ]

    # Interpolate in monomials via a transposed Vandermonde Gram system.
    matrix = [[s**i for i in range(degree + 1)] for s in sample]
    vals = [fn(s * right) for s in sample]
    coeff = solve(
        [
            [sum(u[i] * u[j] for u in matrix) for j in range(degree + 1)]
            + [sum(u[i] * y for u, y in zip(matrix, vals, strict=True))]
            for i in range(degree + 1)
        ],
        1,
    )
    out = [
        sum(coeff[i][0] * F(comb(k, i), comb(degree, i)) for i in range(k + 1))
        for k in range(degree + 1)
    ]
    for t in [F(1, 17), F(7, 19), F(10, 9)]:
        assert sum(a * b for a, b in zip(row(t), out, strict=True)) == fn(t * right)
    return out


def check():
    assert regular() == (F(13, 12), -F(11, 24), F(7, 12))
    e = F(1, 1000)
    for i in range(5):
        values = bernstein(lambda x, i=i: rates(x)[i] * denominator(x), e)
        if i < 2:
            assert 1 <= values[0] / 3 < F(100001, 100000)
        else:
            assert values[0] == 0
        print(
            Rates._fields[i], float(values[0] / 3), float(values[-1] / denominator(e))
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
