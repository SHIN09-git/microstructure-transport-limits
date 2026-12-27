"""Conforming square-wedge extension of a split insulating potential on iso10."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt

import numpy as np

from check10 import material, scalar_symmetry
from hpcheck import (
    D,
    bounded,
    check_lower,
    check_upper,
    lift,
    norm_upper,
    reconcile,
    repair,
)
from hpower import samples, trial


def traces(h, u):
    assert h.shape == (10, 10, 10) and u.shape == (564, 21, 21, 21)
    assert check_upper(h, u) < F(".359047")
    # Only the periodic correction is extended. Its polynomial values match
    # across the period seam, even when the affine part has a jump.
    f = u.copy()
    f[:, :2, :2, :2] -= np.array([-D // 2, D // 2])[None, :, None, None]
    bounded(f)
    idx = np.full(h.shape, -1, dtype=int)
    idx[h] = np.arange(h.sum())
    eye = np.eye(3, dtype=int)

    def site(p):
        return int(idx[tuple(p % 10)])

    faces = []
    for i, p in enumerate(np.argwhere(h)):
        for axis in range(3):
            for t in (0, 1):
                if site(p + (2 * t - 1) * eye[axis]) < 0:
                    faces.append(np.take(f[i], t, axis=axis))
    # 2E and 2d are stored as integer polynomials. Repetition counts the
    # incident low wedges by the phase on the far side of the nearest face.
    edges, deltas = [], []
    for p in np.ndindex(h.shape):
        for i, j in combinations(range(3), 2):
            around = []
            for a, b in ((0, 0), (0, 1), (1, 1), (1, 0)):
                k = site(p + eye[i] * a + eye[j] * b)
                if k < 0:
                    around.append(None)
                else:
                    r = [slice(None)] * 3
                    r[i], r[j] = 1 - a, 1 - b
                    around.append(f[k][tuple(r)])
            sides = [v for v in around if v is not None]
            if not sides or len(sides) == 4:
                continue
            alt = len(sides) == 2 and (around[0] is None) == (around[2] is None)
            if not alt:
                assert all(np.array_equal(v, sides[0]) for v in sides)
            mean = sides[0] + sides[-1]
            for a, v in enumerate(around):
                if v is not None:
                    continue
                for step in (-1, 1):
                    w = around[(a + step) % 4]
                    edges.append(mean)
                    if w is not None:
                        deltas.append(2 * w - mean)
    assert len(faces) == 1032 and len(deltas) == 4 * len(faces)
    return np.array(faces), np.array(edges), np.array(deltas)


def bounds(h, u):
    faces, edges, deltas = traces(h, u)
    for a in (faces, edges, deltas):
        bounded(a)
    total = F(0)
    for v in (faces, faces.transpose(0, 2, 1)):
        a = v[:, 1:].copy()
        a[:, 0] -= v[:, 0]
        total += norm_upper(lift(a, 2)[..., None], 1)
    trace = total / (D**2 * h.size)

    def moments(a):
        w = a[:, 1:].copy()
        w[:, 0] -= a[:, 0]
        val = norm_upper(lift(a, 1)[:, :, None, None], 1)
        der = norm_upper(w[:, :, None, None], 0)
        unit = (2 * D) ** 2 * h.size
        return val / unit, der / unit

    e, ep = moments(edges)
    d, dp = moments(deltas)
    print(
        "surface, E, E', d, d'", *(float(v) for v in (trace, e, ep, d, dp)), flush=True
    )
    assert trace < F(".55") and e < F("3.02") and ep < F("3.38")
    assert d < F(".132") and dp < F(".3")
    # On HL wedges the actual edge value f(0,s) equals E+d. Its derivative
    # can be checked without any cancellation estimates.
    true = []
    for axis in (1, 2):
        for side in (0, 1):
            true.append(np.take(faces, side, axis=axis))
    _, true_der = moments(2 * np.concatenate(true))
    assert true_der < F("1.81")
    print("exposed edge derivative", float(true_der), flush=True)


def root(x):
    q = F(x)
    n = 10**12
    return F(isqrt((q.numerator * n * n) // q.denominator) + 1, n)


def check():
    h = F(1, 10**10)
    alpha = F(23, 20000)
    # e^24 > 1/h
    s = v = F(1)
    for k in range(1, 45):
        v *= F(24, k)
        s += v
    assert s > 1 / h
    d, dp = F(".132"), F(".3")
    e, ep, w, g = F("3.02"), F("3.38"), F("1.81"), F(".55")
    # High: retain the old energy and charge the cross term on the core only.
    added = root(alpha * d / 2) + h * (root(dp / 8) + alpha * root(d / 2))
    high = F(".359047") + added**2 + 2 * 21**3 * h * added
    assert high < F(".3591231")
    # Low: regular pieces, then singular piece over core and exterior separately.
    regular = (
        root(F(".436"))
        + root(e)
        + root(ep / 8)
        + root(g / 6)
        + root(w / 24)
        + root(2 * g / 3)
    )
    smooth = root(dp / 24)
    outside = regular + root(24 * 4 * d / 3) + smooth
    factor = 1 + (1 + alpha + alpha**2) / 3
    core = (
        root(h) * regular
        + root(d * factor / (2 * alpha))
        + h * (smooth + alpha * root(d / 6))
    )
    low = core**2 + outside**2
    print(
        "high, low, core norm, exterior norm",
        float(high),
        float(low),
        float(core),
        float(outside),
    )
    assert low < F("117.6")
    gap = F(".359260") - high - low / 10**6
    print("separation at 10^6 >", float(gap))
    assert gap > F(".000019")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    a, b = samples()
    for h, source in zip((a, b), material("iso10"), strict=True):
        scalar_symmetry(source)
        assert set(zip(*np.where(~h))) == source
    bounds(a, reconcile(a, trial(a, 20, False)))
    assert check_lower(b, repair(b, trial(b, 20, True))) > F(".359260")
    check()
