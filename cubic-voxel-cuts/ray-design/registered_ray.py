"""Sharp position tolerances among nominally optimal side-12 registered rays.

The base line is y=(7*x+133-t)/27, z=(7*x+355)/51 for 0<=t<=1.
Each transverse intercept may vary by d, without a change in slope.
All lengths in the checks below are projected onto x.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import pairwise, product
from math import ceil, floor, sqrt

from fibres import index
from fourth import GROUP
from same_pairs import observations, shifted
from spot import Ray, weights
from triple import quotient
from triple_size import construct, delta, rotate, spectral_types, translations

RAY = Ray(F(7, 27), F(7, 51), F(133, 27), F(355, 51))
CALIBRATED = F(1), F(1, 43)
UNKNOWN = F(26, 79), F(1, 79)
CORNERS = tuple(product((-1, 1), repeat=2))


@cache
def chord(y, z):
    """Scaled offsets Y=-t+27u and Z=51v."""
    return {index(p, 12): w for p, w in weights(RAY, 12, y / 27, z / 51).items()}


def length(a, w):
    return sum(v for i, v in w.items() if a >> i & 1)


def oriented(q):
    diff = delta(q)
    a = sum(1 << i for i, v in enumerate(diff) if v == 1)
    b = sum(1 << i for i, v in enumerate(diff) if v == -1)
    w = chord(F(0), F(0))
    assert length(a, w) != length(b, w)
    return (a, b) if length(a, w) > length(b, w) else (b, a)


def intercepts(t, d, corner):
    i, j = corner
    return -t + 27 * d * i, 51 * d * j


def mesh(t, d):
    """Vertices of a box cut by integer Y, Z and Y-Z lines."""
    lo, bottom = intercepts(t, d, (-1, -1))
    hi, top = intercepts(t, d, (1, 1))
    A = [lo, hi, *map(F, range(ceil(lo), floor(hi) + 1))]
    B = [bottom, top, *map(F, range(ceil(bottom), floor(top) + 1))]
    pts = set(product(A, B))
    for k in range(ceil(lo - top), floor(hi - bottom) + 1):
        pts.update((y, y - k) for y in A[:2] if bottom <= y - k <= top)
        pts.update((z + k, z) for z in B[:2] if lo <= z + k <= hi)
    return [chord(y, z) for y, z in sorted(pts)]


def knots(t, d):
    """Parameter values when a grid vertex crosses an edge or a corner crosses a diagonal."""
    values = {F(0), d}
    for a, b in [(-t, 27), (F(0), 51), (-t, 78), (-t, 24)]:
        for k in range(ceil(a - b * d), floor(a + b * d) + 1):
            values.add(abs(k - a) / b)
    return sorted(values)


def lower(pairs, t, d, known):
    """Enlarge each family by allowing every common site to be filled independently."""
    w = mesh(t, d)
    scores = []
    for a, b in pairs:
        ap = [length(a, x) for x in w]
        bp = [length(b, x) for x in w]
        if known:
            scores.append(min(u - v for u, v in zip(ap, bp, strict=True)))
            continue
        common = [[(i, v) for i, v in x.items() if not ((a | b) >> i & 1)] for x in w]
        scores.append(
            min(
                ap[j] - bp[k] - sum(max(0, v - w[j].get(i, 0)) for i, v in common[k])
                for j, k in product(range(len(w)), repeat=2)
            )
        )
    return min(scores)


def intervals(legal, d, known):
    """An affine nonpositive witness on every subinterval of the optimal segment."""
    special = CALIBRATED[0] if known else UNKNOWN[0]
    ts = {F(0), special, F(1)}
    for i, j in CORNERS:
        for a in (27 * d * i, 27 * d * i - 51 * d * j):
            ts.update(a - k for k in range(ceil(a - 1), floor(a) + 1))
    qs = sorted(legal)
    for lo, hi in pairwise(sorted(ts)):
        word = qs[9 if known or hi <= special else 41]
        a, b = oriented(word)
        perms = [((1, -1), (1, -1))] if known else list(product(CORNERS, repeat=2))
        candidates = []
        # A real translated pair. Every undecided cycle is common to both.
        for step in legal[word]:
            base, cycles = construct(delta(word), step)
            perm = shifted(12, GROUP, GROUP.index(step))
            image = rotate(base, perm)
            if base & a != a:
                base, image = image, base
            assert base ^ image == a | b and base & a == a
            candidates.append((base, image, cycles, perm))
        found = False
        for (A, B, cycles, perm), (ca, cb) in product(candidates, perms):

            def gap(t, ca=ca, cb=cb, A=A, B=B):
                x = chord(*intercepts(t, d, ca))
                y = chord(*intercepts(t, d, cb))
                return {
                    i: x.get(i, 0) - y.get(i, 0) for i in x.keys() | y.keys()
                }, length(A, x) - length(B, y)

            coeff, _ = gap((lo + hi) / 2)
            fill = sum(c for c in cycles if length(c, coeff) < 0)

            def val(t, gap=gap, fill=fill):
                c, s = gap(t)
                return s + length(fill, c)

            if all(val(t) == 0 if t == special else val(t) < 0 for t in [lo, hi]):
                assert val((lo + hi) / 2) == (val(lo) + val(hi)) / 2
                assert not fill & (A | B)
                assert (
                    rotate(A | fill, perm) == B | fill
                    or rotate(B | fill, perm) == A | fill
                )
                observations(12, (A | fill, B | fill))
                found = True
                break
        assert found, (lo, hi)
    assert len(ts) - 1 == (7 if known else 8)
    print("verified sharpness on", len(ts) - 1, "intercept intervals")


def verify():
    legal, _ = translations(spectral_types())
    assert len(legal) == 59 and quotient() in legal
    pairs = list(map(oriented, sorted(legal)))
    w = chord(F(0), F(0))
    counts = Counter(length(a, w) - length(b, w) for a, b in pairs)
    assert sum(w.values()) == 12 and min(counts) == F(4, 7) and counts[F(4, 7)] == 7
    assert RAY.speed2 * min(counts) ** 2 == F(3660976, 10323369)
    print(
        "minimum axial gap",
        min(counts),
        "Euclidean",
        float(min(counts)) * sqrt(RAY.speed2),
    )
    for known, (t, d) in enumerate((UNKNOWN, CALIBRATED)):
        steps = knots(t, d)
        values = [lower(pairs, t, u, known) for u in steps]
        print(
            "known position",
            bool(known),
            "t",
            t,
            "breakpoints",
            list(zip(steps, values)),
            flush=True,
        )
        expected = (
            [(0, F(4, 7)), (F(1, 78), F(2, 7)), (F(1, 51), F(16, 119)), (d, 0)]
            if known
            else [
                (0, F(4, 7)),
                (F(1, 237), F(193, 553)),
                (F(53, 6162), F(2399, 14378)),
                (F(26, 2133), F(88, 4977)),
                (d, 0),
            ]
        )
        assert list(zip(steps, values, strict=True)) == expected
        assert min(values[:-1]) > 0 and values[-1] == 0
        intervals(legal, d, known)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
