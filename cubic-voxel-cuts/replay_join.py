"""Rational stitching from c=2 to the insulating endpoint. No solver needed."""

from fractions import Fraction as F
from math import isqrt

from replay_band import check as polynomial_check
from replay_edges import check as edge_check

# Each row: contrast limits, wedge exponent (ppm), A coefficients,
# B anchor, B edge exponent (ppm), B resistance coefficients.
ROWS = (
    (85000, 145000, 4000, ".359312", "50.03", 96000, 4109, "2.77469", ".00000003245"),
    (145000, 385000, 2400, ".359206", "64.70", 240000, 2599, "2.77806", ".00000000844"),
    (
        385000,
        1120000,
        1200,
        ".359127",
        "101.36",
        700000,
        1522,
        "2.78048",
        ".000000001825",
    ),
    (
        1120000,
        2500000,
        770,
        ".359098",
        "142.32",
        1300000,
        1117,
        "2.78139",
        ".000000000787",
    ),
)
B_ZERO = F(".359260")
MARGIN = F(1, 10000)


def root(x):
    den = 10**12
    x = F(x)
    return F(1 + isqrt(x.numerator * den * den // x.denominator), den)


def exp_lower(x):
    s = b = F(1)
    for i in range(1, 65):
        b *= x / i
        s += b
    return s


def upper(alpha):
    """Three disjoint regions in each low-conductivity wedge."""
    h = F(1, 10**10)
    rho = F(1, 100)
    outside = F("4.61")
    between = F("18.43")
    assert exp_lower(outside) > 1 / rho and exp_lower(between) > rho / h
    E, Ep, D, Dp, W, A = map(F, ("3.02", "3.38", ".132", ".30", "1.81", ".55"))
    regular = (
        root(F(".436"))
        + root(3 * E / 4)
        + root(Ep / 16)
        + root(A / 6)
        + root(W / 24)
        + root(2 * A / 3)
    )
    extra = root(alpha * D / 2) + h * (root(Dp / 8) + alpha * root(D / 2))
    high = F(".359047") + extra**2 + 2 * 21**3 * h * extra
    exterior = regular + root(Dp / 24) + root(4 * D * outside / 3)
    middle = root(rho) * regular + rho * root(Dp / 24) + root(4 * D * between / 3)
    f = 1 + (1 + alpha + alpha**2) / 3
    core = (
        root(h) * regular
        + h * root(Dp / 24)
        + h * alpha * root(D / 6)
        + root(D * f / (2 * alpha))
    )
    return high, exterior**2 + middle**2 + core**2


def check():
    polynomial_check()
    edge_check()
    end = 85000
    for left, right, alpha, a, b, c, beta, d, e in ROWS:
        assert left == end and left <= c <= right and left < right
        assert 0 < beta < 1000000 and alpha > 0
        a, b, d, e = map(F, (a, b, d, e))
        assert min(a, b, d, e) > 0
        x, y = upper(F(alpha, 10**6))
        assert x < a and y < b
        for t in (left, right):
            assert (a + b / t + MARGIN) * (d + e * t) < 1
        print(
            left,
            right,
            "endpoint gaps",
            *(float(1 / (d + e * t) - a - b / t) for t in (left, right)),
        )
        end = right
    assert end == 2500000
    assert B_ZERO > a + b / end + MARGIN
    print(
        "Insulating flux from", end, "onward. Endpoint gap", float(B_ZERO - a - b / end)
    )
    print("Conditional on the field checks: K_B - K_A > 1/10000 for every c >= 2.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
