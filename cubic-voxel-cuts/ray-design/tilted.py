"""One loading direction for unknown contrast and unknown angular misalignment.

The order of all bounds is R0, R1, R3, R2. Nodal proposals use SciPy.
The energies, cross terms and final comparisons are rational.
"""

from fractions import Fraction as F
from itertools import pairwise
from math import isqrt
from typing import NamedTuple

from fit_vertex import propose, rounded
from flag_current import assess, links, trial
from four_paths import N, high, rank_family
from vertex_field import magnitude, verify_field

ORDER = (0, 1, 3, 2)
MICRO = 10**6
CASES = [
    (400, (4, 1, -2), 16, F(3, 1000), 5),
    (500, (9, 2, -5), 155, F(3, 100), 33),
    (1000, (6, 1, -4), 424, F(7, 100), 67),
]


def root(q, upper=True):
    assert q >= 0
    d = 10**16
    a = isqrt(q.numerator * d**2 // q.denominator)
    return F(a + int(upper), d)


def frame(u):
    x, y, z = u
    assert x or y
    return [u, (-y, x, 0), (-z * x, -z * y, x * x + y * y)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def combine(first, second):
    a, b = first
    c, d = second
    return (
        {i: x + c[i] for i, x in a.items()},
        {v: {i: x + d[v][i] for i, x in row.items()} for v, row in b.items()},
    )


def upper(rank, d, u):
    """Potential Gram matrix in the frame. No mixed transverse entry is needed."""
    eps = F(1, d)
    basis = frame(u)
    v = propose(rank, eps, basis)
    fields = [rounded(rank, eps, t, x) for t, x in zip(basis, v.T, strict=True)]

    def work(t, field):
        return verify_field(rank, eps, t, *field).at(eps) * magnitude(t)

    a = work(u, fields[0])
    transverse = cross2 = F(0)
    for p, field in zip(basis[1:], fields[1:], strict=True):
        b = work(p, field)
        c = (work(add(u, p), combine(fields[0], field)) - a - b) / 2
        assert c * c <= a * b
        transverse += b / magnitude(p)
        cross2 += c * c / (magnitude(u) * magnitude(p))
    return a / magnitude(u), transverse, cross2


def lower(rank, u):
    """Face-only trial in the high phase. Its dissipation is independent of eta."""
    if rank == 0:
        return F(0), F(0)
    scale = 1 << 35
    mask = high(rank_family()[rank])
    arcs = list(links(mask, False))
    current = trial(mask, arcs, u, 0, scale)
    w = [
        F(sum(j * a.delta[i] for j, a in zip(current, arcs, strict=True)), N**3 * scale)
        for i in range(3)
    ]
    q = assess(mask, arcs, current, u, scale)
    assert q.core == 0 and q.regular > 0
    assert sum(x * y for x, y in zip(w, u, strict=True)) ** 2 == q.work2
    a = q.work2 / (magnitude(u) * q.regular)
    b = sum(x * x for x in w) / q.regular - a
    assert a > 0 and b >= 0
    return a, b


class Cone(NamedTuple):
    low: F
    side: F
    high: F
    trace: F
    cross2: F

    def interval(self, tau):
        assert isinstance(tau, F) and tau >= 0
        a = max(F(0), root(self.low, False) - tau * root(self.side))
        b = self.high + 2 * tau * root(self.cross2) + tau**2 * self.trace
        assert 0 <= a * a / (1 + tau**2) <= b
        return a * a / (1 + tau**2), b


def evaluate(d, u):
    return [Cone(*lower(r, u), *upper(r, d, u)) for r in ORDER]


def check(d, u, fields, tau, error):
    intervals = [p.interval(tau) for p in fields]
    gap = min(a - y for (_, y), (a, _) in pairwise(intervals))
    assert gap * MICRO > 2 * error
    # The measurements may include additive error. Thresholds bisect the gaps.
    cuts = []
    for (_, y), (a, _) in pairwise(intervals):
        t = F(round((a + y) * 10**9 / 2), 10**9)
        assert y + F(error, MICRO) < t < a - F(error, MICRO)
        cuts.append(t)
    print("rho >=", d * d, u, "tan <=", tau, "gap", float(gap * MICRO), "error", error)
    print(
        "bounds x1e6",
        [
            (round(float(x * MICRO), 3), round(float(y * MICRO), 3))
            for x, y in intervals
        ],
    )
    print("thresholds x1e6", [round(float(v * MICRO), 3) for v in cuts], flush=True)
    return intervals, cuts


def verify():
    for d, u, noise, tau, tilted_noise in CASES:
        fields = evaluate(d, u)
        check(d, u, fields, F(0), noise)
        check(d, u, fields, tau, tilted_noise)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
