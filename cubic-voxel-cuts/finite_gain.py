"""Finite square-root gain: combine a trace functional on B and a wedge trial on A."""

from fractions import Fraction as F

import numpy as np

from check10 import material, scalar_symmetry
from edge_gap import geometry, moments_of_profile, network, pi_box, profile, root
from hpcheck import check_lower, check_upper, reconcile, repair
from hpower import samples, scalar, trial
from wedge import bounds


def weights(h, u, lo):
    hi = check_upper(h, u)
    assert F(".359260") < lo <= hi < F(".359322")
    faces, edges = geometry(h)
    q, size, J, err, _ = moments_of_profile(*profile(u, edges))
    _, g, b = network(len(u), faces, edges, q, size)
    norm2 = F(sum(x * x for x in q), size**2)
    assert norm2 > 0
    assert g * g < F("2.81") ** 2 * norm2
    assert b * b < F("2.03") ** 2 * norm2
    main = (norm2 + J - err) / 2 - (g + F("1.95") * b) * root(F(".062"))
    assert main > F("13.99") * root(norm2)
    print("normalized mean jump >", float(main / root(norm2)), flush=True)


def exponential(x, n):
    y = term = F(1)
    for i in range(1, n + 1):
        term *= F(x, i)
        y += term
    return y


def estimates():
    pi, _ = pi_box()
    e = F(1, 500)
    assert exponential(F("1.39"), 20) > 4
    disk = root(16 / pi - 1) / pi
    ring = root((F("1.39") + F(1, 4) + F(1, 48)) * 2 / pi)
    trace = F("2.81") + F("2.03") * (disk + ring)
    assert trace < F("6.22")
    drift = F("2.03") * 19 * root(F(3, 1) / pi) * root(F(4, 3) ** 3) * root(8) / 4
    assert drift < 42
    gain = (
        (F("13.99") - 42 * 4 * e / pi) / (1 + (F("6.22") + root(e / 6)) * root(e))
    ) ** 2 / 1000
    print("lower coefficient for B", float(gain))
    assert gain > F(".117")

    # A uses the same square-wedge formula with a different exponent
    # and a second split at y/rho = z.
    h = F(1, 10**10)
    rho = F(1, 1000)
    alpha = F(23, 10000)
    assert exponential(7, 32) > 1 / rho and exponential(17, 45) > rho / h
    e0, ep, d, dp, w, g = map(F, ("3.02", "3.38", ".132", ".3", "1.81", ".55"))
    p = root(alpha * d / 2) + h * (root(dp / 8) + alpha * root(d / 2))
    high = F(".359047") + p * p + 2 * 21**3 * h * p
    assert high < F(".359199")
    regular = (
        root(F(".436"))
        + root(3 * e0 / 4)
        + root(ep / 16)
        + root(g / 6)
        + root(w / 24)
        + root(2 * g / 3)
    )
    factor = 1 + (1 + alpha + alpha**2) / 3
    outer = regular + root(dp / 24) + root(4 * d * 7 / 3)
    inner = (
        root(rho) * regular
        + rho * root(dp / 24)
        + h * alpha * root(d / 6)
        + root(d * (factor / (2 * alpha) + F(68, 3)))
    )
    low = outer**2 + inner**2
    assert low < F("68.2")
    print("high and unweighted low for A", float(high), float(low))
    for t in (0, e):
        gap = F(".359260") + F(".117") * t - F(".359199") - F("68.2") * t * t
        print("endpoint", float(t), "gap", float(gap))
        assert gap > F(".000022")


def main():
    a, b = samples()
    for h, source in zip((a, b), material("iso10"), strict=True):
        scalar_symmetry(source)
        assert set(zip(*np.where(~h))) == source
    lo = check_lower(b, repair(b, trial(b, 20, True)))
    kit = scalar(20)
    bounds(a, reconcile(a, trial(a, 20, False, kit)))
    weights(b, reconcile(b, trial(b, 20, False, kit)), lo)
    estimates()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    main()
