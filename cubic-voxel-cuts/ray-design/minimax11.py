"""Prove a sharp separation guarantee for one fixed extra ray, side 11.

After the integer screen, all coordinates in this file are homogeneous Python integers.
"""

from fractions import Fraction as F
from math import gcd

import numpy as np

from slab_screen import inputs, screen, sections, tensor
from spot import Ray

ZERO = (0, 0, 0, 0, 0)
ONE = (0, 0, 0, 0, 1)


def dot(p, w):
    return p[0] * w[0] + p[1] * w[1] + p[2] * w[2] + p[3] * w[3] + p[4] * w[4]


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q, strict=True))


def check_polygon(poly):
    """The cyclic list must contain just the true vertices of a convex polygon."""
    assert len(poly) >= 3
    signs = set()
    for i, (x, y, z) in enumerate(poly):
        a, b, c = poly[i - 1]
        for j, (u, v, w) in enumerate(poly):
            if j not in (i, (i - 1) % len(poly)):
                area = (a * y - b * x) * w + (b * z - c * y) * u + (c * x - a * z) * v
                assert area and z > 0
                signs.add(area > 0)
    assert len(signs) == 1


def start(left, right):
    """Vertices of two polygons' Cartesian product, each with incident facet bits."""

    check_polygon(left)
    check_polygon(right)

    def active(i, n):
        return 1 << i | 1 << ((i + 1) % n)

    return {
        (u * f, a * f, v * d, b * d, d * f): active(i, len(left))
        | active(j, len(right)) << len(left)
        for i, (u, a, d) in enumerate(left)
        for j, (v, b, f) in enumerate(right)
    }


def split(poly, w, flag):
    """Intersect only true edges, retaining exact constraint incidence masks."""
    neg = []
    pos = []
    cut = {}
    for p, m in poly.items():
        x = dot(p, w)
        if x < 0:
            neg.append((p, m, -x))
        elif x > 0:
            pos.append((p, m, x))
        else:
            cut[p] = m | flag
    if not neg:
        return None, poly
    if not pos:
        return poly, None
    for p, m, x in neg:
        for q, n, y in pos:
            common = m & n
            if common.bit_count() < 3:
                continue
            # The minimal face containing p and q is an edge exactly when
            # no third vertex satisfies all their common tight constraints.
            if any(r != p and r != q and not (common & ~s) for r, s in poly.items()):
                continue
            t = [a * y + c * x for a, c in zip(p, q, strict=True)]
            d = gcd(*t)
            z = tuple(s // d for s in t)
            assert z not in cut
            cut[z] = common | flag
    assert len(cut) >= 4
    return {p: m for p, m, _ in neg} | cut, {p: m for p, m, _ in pos} | cut


def excess(p, y, target):
    """Sign of the squared gap minus the target. Denominators are positive."""
    _, a, _, b, d = p
    return (
        target[1] * y * y * (a * a * (b * b + d * d) + b * b * d * d)
        - target[0] * a * a * b * b * d * d
    )


def exclude_signed(poly, forms, flag, target, record):
    """Exclude the possibility that every oriented form is above threshold."""
    winners = set()
    ties = []
    for p in poly:
        scores = [dot(p, w) for w in forms]
        i = min(range(len(forms)), key=scores.__getitem__)
        y = scores[i]
        value = excess(p, y, target)
        assert y <= 0 or value <= 0, (p, scores)
        if y > 0 and value == 0:
            ties.append(p)
        winners.add(i)
    if len(winners) == 1:
        if ties and record is not None:
            record(ties)
        return
    for w in forms:
        if not any((y := dot(p, w)) > 0 and excess(p, y, target) >= 0 for p in poly):
            return
    i, j = sorted(winners)[:2]
    left, right = split(poly, sub(forms[i], forms[j]), flag)
    # Drop the larger form on each half: it cannot change the lower envelope.
    if left:
        exclude_signed(left, forms[:j] + forms[j + 1 :], flag << 1, target, record)
    if right:
        exclude_signed(right, forms[:i] + forms[i + 1 :], flag << 1, target, record)


def exclude(poly, forms, flag, target, record):
    """If both signs could break the bound, split at zero before orienting."""
    oriented = []
    undecided = None
    for w in forms:
        pos = neg = False
        for p in poly:
            y = dot(p, w)
            if excess(p, y, target) >= 0:
                if y < 0:
                    neg = True
                else:
                    pos = True
        if not pos and not neg:
            return
        if pos and neg:
            undecided = w
        oriented.append(w if pos else tuple(-x for x in w))
    if undecided is not None:
        left, right = split(poly, undecided, flag)
        assert left and right
        exclude(left, forms, flag << 1, target, record)
        exclude(right, forms, flag << 1, target, record)
    else:
        exclude_signed(poly, oriented, flag, target, record)


def exact(M, left, right, target=(89, 81), record=None):
    """Within a slab, the only non-affine term is min(Y crossing, Z crossing)."""
    p, S, _, Y, B = left
    q, T, _, Z, C = right
    poly = start(p, q)
    lines = []
    base = np.zeros((M.shape[-1], 5), np.int64)
    for i in range(len(M)):
        u = (1, S.index(i), 0, 0, -i) if i in S else ZERO
        v = (0, 0, 1, T.index(i), -i) if i in T else ZERO
        a = M[i, Y[i], Z[i]]
        b = M[i, Y[i], C[i]]
        c = M[i, B[i], Z[i]]
        d = M[i, B[i], C[i]]
        base += d[:, None] * ONE + (b - d)[:, None] * u + (c - d)[:, None] * v
        coeff = a - b - c + d
        if u != ZERO and v != ZERO and np.any(coeff):
            lines.append((u, v, coeff))

    def visit(P, m, j, flag):
        if j == len(lines):
            exclude(P, list(map(tuple, m.tolist())), flag, target, record)
            return 1
        u, v, h = lines[j]
        l, r = split(P, sub(u, v), flag)
        total = 0
        if l:
            total += visit(l, m + h[:, None] * u, j + 1, flag << 1)
        if r:
            total += visit(r, m + h[:, None] * v, j + 1, flag << 1)
        return total

    return visit(poly, base, 0, 1 << (len(p) + len(q)))


def all_ties(M, planes, left, value):
    """Classify optimum vertices and faces within the surviving polygon pairs."""

    def ray(i, j, point):
        u, a, v, b, d = point
        return Ray(
            F(d, a), F(d, b), planes[i].shift - F(u, a), planes[j].shift - F(v, b)
        )

    faces = set()

    def collect(i, j):
        def record(ties):
            # If two equal optima are joined in such a leaf, the active
            # minimum is affine and h is constant along that segment.
            faces.add(tuple(sorted(ray(i, j, pt) for pt in ties)))

        return record

    count = sum(exact(M, planes[i], planes[j], value, collect(i, j)) for i, j in left)
    return count, faces


def check():
    data = list(sections())
    assert len(data) == 2926
    M = tensor()
    # Use a strictly lower screening threshold so equality is retained.
    cut = F(89, 81) * F(999999, 1000000)
    left, checks, survivors = screen(M, *inputs(data, (cut.numerator, cut.denominator)))
    print(
        "first pass",
        left,
        "triangle pairs tested",
        checks,
        "kept",
        len(survivors),
        flush=True,
    )
    count, faces = all_ties(M, data, survivors, (89, 81))
    p = F(2, 9)
    assert faces == {(Ray(p, p, F(i, 9), F(77 - i, 9)),) for i in (25, 52)}
    assert (left, checks, len(survivors), count) == (224727, 5194479, 24, 67)
    print("affine regions checked", count, "upper bound sqrt(89)/9")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
