"""Exact chord weights, offset extrema and square-aperture averages."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import lcm
from typing import NamedTuple

from voxel_data import material, small


class Ray(NamedTuple):
    p: F
    q: F
    b: F
    c: F

    @property
    def speed2(self):
        return 1 + self.p**2 + self.q**2


PEAK = Ray(F(3, 10), F(3, 10), F(3), F(4))
SLICE = Ray(F(1, 2), F(0), F(5, 2), F(9, 2))


def weights(ray, n=10, du=F(0), dv=F(0)):
    """x-length in each half-open voxel, indexed from zero."""
    p, q, b, c = map(F, ray)
    b += du
    c += dv
    cuts = {F(i) for i in range(n + 1)}
    for slope, offset in ((p, b), (q, c)):
        if slope:
            for j in range(n + 1):
                t = (j - offset) / slope
                if 0 < t < n:
                    cuts.add(t)
    out = {}
    order = sorted(cuts)
    for left, right in pairwise(order):
        x = (left + right) / 2
        key = (int(x), (p * x + b) // 1, (q * x + c) // 1)
        if min(key) >= 0 and max(key) < n:
            out[key] = right - left
    return out


def nodes(ray, d):
    """A common rectangular mesh. SLICE uses the fixed z layer, by a left limit at 1/2."""
    assert 0 <= d <= F(1, 2) and ray in (PEAK, SLICE)
    r = 10 if ray == PEAK else 2
    return sorted({-d, d} | {F(j, r) for j in range(-r, r + 1) if abs(F(j, r)) <= d})


def samples(ray, d):
    mesh = nodes(ray, d)
    w = {
        (s, t): weights(ray, du=s, dv=t)
        for s, t in product(mesh, mesh if ray == PEAK else [0])
    }
    den = lcm(*(v.denominator for row in w.values() for v in row.values()))
    return {pt: {p: int(den * a) for p, a in row.items()} for pt, row in w.items()}, den


def total(w, mask):
    return sum(a for p, a in w.items() if p in mask)


def measures(ray, d):
    w, den = samples(ray, d)
    a, b = material("iso10")
    f = small()
    pos = {p for p in f if f[p] > 0}
    neg = set(f) - pos
    same = min(total(row, pos) - total(row, neg) for row in w.values())
    low = min(total(row, a) for row in w.values())
    high = max(total(row, b) for row in w.values())
    plus = {x: total(row, pos) for x, row in w.items()}
    minus = {x: total(row, neg) for x, row in w.items()}
    zeros = {x: [(p, v) for p, v in row.items() if p not in f] for x, row in w.items()}
    worst, x, y = min(
        (
            plus[x] - minus[y] - sum(max(0, v - w[x].get(p, 0)) for p, v in zeros[y]),
            x,
            y,
        )
        for x, y in product(w, repeat=2)
    )
    common = {p for p, v in zeros[y] if v > w[x].get(p, 0)}
    assert total(w[x], pos | common) - total(w[y], neg | common) == worst
    return tuple(F(u, den) for u in (same, low, high, worst)), (x, y, common)


def average(ray, d):
    """Average over uniform independent offsets [-d,d]^2 in the x=0 plane."""
    w, den = samples(ray, d)
    f = small()
    value = {
        pt: F(sum(f.get(p, 0) * v for p, v in row.items()), den)
        for pt, row in w.items()
    }
    if not d:
        return value[0, 0]
    grid = nodes(ray, d)
    edges = list(pairwise(grid))
    if ray == SLICE:
        return sum((r - l) * (value[l, 0] + value[r, 0]) / 2 for l, r in edges) / (
            2 * d
        )
    integral = F(0)
    for (l, r), (u, v) in product(edges, repeat=2):
        # Split from southwest to northeast, also on every diagonal cell.
        integral += (
            (r - l)
            * (v - u)
            * (2 * value[l, u] + value[r, u] + value[l, v] + 2 * value[r, v])
            / 6
        )
    return integral / (4 * d * d)


def exact(ray, d):
    """Same-ray lower bound, min A, max B and worst common fill, in x units."""
    if ray == SLICE:
        return 4 - 2 * d, F(4), 4 * d, 4 - 16 * d
    t = max(F(0), 10 * d - 1)
    u = max(F(0), 10 * d - 2)
    return (
        6 - (20 * d + 4 * t) / 3,
        7 - (10 * d + 2 * t + u) / 3,
        1 + (10 * d + 2 * t) / 3,
        6 - (80 * d + 2 * t) / 3,
    )


def aperture(ray, d):
    """Exact mean as a piecewise cubic integral divided by d^2."""
    if ray == SLICE:
        return 4 - d
    if d <= F(1, 10):
        return 6 - 25 * d / 9
    if d <= F(3, 10):
        return (6000 * d**2 - 6000 * d**3 - 15 * d - 1) / (900 * d**2)
    return (-520 * d**3 + 516 * d**2 - 12 * d + 1) / (72 * d**2)


def check():
    assert __debug__, "Use Python without -O."
    for ray, parts, root in [(PEAK, 5, F(1, 5)), (SLICE, 1, F(1, 4))]:
        for j in range(2 * parts + 1):
            d = F(j, 4 * parts)
            result, pair = measures(ray, d)
            assert result == exact(ray, d), (ray, d, result, exact(ray, d))
            if d == root:
                x, y, common = pair
                print("tie", ray, x, y, sorted(common))
                assert result[-1] == 0
                positive = {p for p, v in small().items() if v == 1}
                tied = total(weights(ray, 10, *x), positive | common)
                assert tied == (4 if ray == PEAK else 5)
        for j in range(4 * parts + 1):
            d = F(j, 8 * parts)
            assert aperture(ray, d) == average(ray, d)
        for d in (F(0), F(1, 10), F(1, 5), F(1, 4), F(3, 10), F(1, 2)):
            s, a, b, g = exact(ray, d)
            print("peak" if ray == PEAK else "slice", d, s, a - b, g, average(ray, d))
    assert exact(PEAK, F(11, 30))[0] == 0
    assert exact(PEAK, F(12, 35))[1] == exact(PEAK, F(12, 35))[2]


if __name__ == "__main__":
    check()
