"""Certified weak-contrast coefficient for W73. Uses the parent's trial/verification routines."""

from fractions import Fraction as F

from local_windows import verify

# The exact bounds below are deliberately wider than the integer certificate.
MOMENTS = ((F(".080347"), F(".080787")), (F(".081233"), F(".081674")))
LIMIT = F(6, 5)


def margin(rho):
    """Lower bound on (K0-K3)*(1+t)/t**4, 1 < rho <= 6/5."""
    rho = F(rho)
    if not 1 < rho <= LIMIT:
        raise ValueError("use 1 < rho <= 6/5")
    (_, b), (c, _) = MOMENTS
    z = ((rho - 1) / (rho + 1)) ** 2
    return c / (1 - 3 * c * z) - b / (1 - (1 - 3 * b / 2) * z)


def analytic():
    (a, b), (c, d) = MOMENTS
    assert 0 < a < b < c < d < F(2, 9)
    assert F(".00002787") < (c - b) / 16 < (d - a) / 16 < F(".00008294")
    z = ((LIMIT - 1) / (LIMIT + 1)) ** 2
    numerator = c - b - z * c * (1 - 9 * b / 2)
    assert margin(LIMIT) > numerator > F(".0000187")
    assert numerator * z**2 / (1 + F(1, 11)) > F("1.17e-9")
    return numerator


def project(order):
    import numpy as np
    from edge_modes import cache
    from hpower import mapping
    from weak_series import enclose, search

    masks = verify("W73")
    full = np.ones((12,) * 3, dtype=bool)
    kits = []
    for dual in (False, True):
        # Local element matrices do not depend on the cell size.
        S, drive, reconstruct, _, inv = cache(order, dual)
        kits.append((S, drive, reconstruct, mapping(full, order, dual), inv))

    def trial(mask):
        signs = np.array(
            [2 * (mask >> i & 1) - 1 for i in range(full.size)], dtype=np.int64
        )
        v = enclose(
            signs,
            order,
            full,
            *(search(full, signs, order, dual, kit) for dual, kit in enumerate(kits)),
        )
        assert v[0] <= 0 <= v[1]
        return v[2:]

    intervals = []
    for rank, mask in zip((0, 3), masks, strict=True):
        lo, hi = trial(mask)
        print("rank", rank, "fourth moment", float(lo), float(hi), flush=True)
        intervals.append((lo, hi))
    return intervals


def check():
    (a, b), (c, d) = project(20)
    print("difference N3-N0", float(c - b), float(d - a))
    (l0, u0), (l3, u3) = MOMENTS
    assert l0 < a <= b < u0 < l3 < c <= d < u3
    print("uniform scaled gap, 1 < rho <= 1.2:", float(analytic()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
