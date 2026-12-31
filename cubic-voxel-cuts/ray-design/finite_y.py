"""One directional effective conductivity separates all four, at finite contrast."""

from fractions import Fraction as F
from functools import cache

from edge_trial import bernstein, denominator, rates
from flag_current import flux
from flag_potential import potential

ORDER = (0, 2, 1, 3)
UNIT = F(1, 1000000)


@cache
def upper_trials():
    return tuple(potential(r) for r in ORDER[:-1])


@cache
def lower_trials(d):
    return tuple(flux(r, weight=1 / d) for r in ORDER)


def bounds(d):
    """Bounds at the SINGLE known contrast d^2. Last upper bound is the Voigt bound."""
    eps = F(1, d)
    v = rates(eps)
    lower = [eps * q.normalized_lower(eps, v.dual) for q in lower_trials(d)]
    upper = [eps * q.normalized_upper(eps, v.primal) for q in upper_trials()]
    upper.append((7 + 20 * eps**2) / 27)
    assert all(0 < a <= b for a, b in zip(lower, upper, strict=True))
    return lower, upper


def check_interval():
    """Uniform bounds on K/eps for 0 < eps <= 1/400."""
    E = F(1, 400)
    den = bernstein(denominator, E)
    assert min(den) > 0

    def majorant(i):
        num = bernstein(lambda x: rates(x)[i] * denominator(x), E)
        return max(x / y for x, y in zip(num, den, strict=True))

    primal = majorant(1)
    dual = majorant(0)
    assert primal < F("1.002244") and dual < F("1.000545")
    lo = [q.normalized_lower(E, dual) for q in lower_trials(400)]
    hi = [q.normalized_upper(E, primal) for q in upper_trials()]
    assert all(x > F(y, 1000) for x, y in zip(lo, [285, 751, 1028, 1846], strict=True))
    assert all(x < F(y, 1000) for x, y in zip(hi, [338, 982, 1612], strict=True))
    gap = min(x - y for x, y in zip(lo[1:], hi, strict=True))
    assert gap > F(46, 1000)
    print(
        "rho >= 160000, normalized bounds", list(map(float, lo)), list(map(float, hi))
    )


def separate(d_small, d_large, error, summary_low, summary_high):
    """Contrast unknown within [d_small^2,d_large^2]. Use monotonicity in eta."""
    assert 1 <= d_small <= d_large
    lo = bounds(d_large)[0]
    hi = bounds(d_small)[1]
    gap = min(x - y for x, y in zip(lo[1:], hi[:-1], strict=True))
    assert gap > 2 * error * UNIT
    assert all(x > y * UNIT for x, y in zip(lo, summary_low, strict=True))
    assert all(x < y * UNIT for x, y in zip(hi[:-1], summary_high, strict=True))
    print("rho", d_small**2, d_large**2, "gap in 1e-6", float(gap / UNIT))
    for r, x, y in zip(ORDER, lo, hi, strict=True):
        print("R", r, float(x), float(y))
    return lo, hi


def verify():
    check_interval()
    separate(1000, 1000, 153, [291, 837, 1244, 3966], [313, 939, 1541])
    separate(900, 1100, 50, [265, 766, 1147, 3925], [350, 1047, 1718])
    # At contrast one the continuous answer is identically one.
    lo, hi = bounds(1)
    assert max(lo) <= 1 <= min(hi)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
