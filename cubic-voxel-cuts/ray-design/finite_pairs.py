"""Finite ordered differences, zero extension of the marked phase only."""

from collections import Counter
from math import comb

from fibres import cells, index
from four_paths import components
from same_pairs import observations
from voxel_data import small

N = 11
POINTS = cells(N)
CENTERS = cells(10)
TRIANGLE = ((52, 225, 240, 497), (135, 153, 224, 227, 257, 315, 336, 341, 472, 486))
FULL_GAP = (
    (52, 225, 327, 420, 474),
    (135, 153, 224, 227, 257, 315, 336, 384, 431, 472),
)
TETRAHEDRON = (
    (68, 281, 288, 322, 327, 463, 466, 481, 488),
    (
        143,
        146,
        153,
        165,
        167,
        315,
        341,
        348,
        351,
        358,
        371,
        378,
        382,
        384,
        385,
        387,
        413,
        423,
        426,
        432,
        437,
    ),
)


def flip(p):
    return tuple(9 - t for t in p)


def shifts(size):
    assert size in (3, 4)
    return [t for t in cells(2) if sum(t) % 2 == 0][:size]


def seed(site_size):
    plus, minus = TRIANGLE if site_size == 3 else TETRAHEDRON
    return [int(i in plus) - int(i in minus) for i in range(500)]


def instance(volume):
    if volume == 258:
        plus, minus = FULL_GAP
        return build(3, [int(i in plus) - int(i in minus) for i in range(500)])
    assert volume in (252, 288, 312)
    size = 3 if volume == 252 else 4
    z = seed(size)
    if volume == 312:
        for i in (94, 194, 341):
            z[i] += 1
    return build(size, z)


def build(size, z):
    """Q times the positive and negative parts of F, each corrected by the same Z."""
    assert len(z) == 500 and all(type(v) is int for v in z)
    f = small()
    pts = shifts(size)
    groups = []
    for sign in (1, -1):
        arr = Counter()
        for i, p in enumerate(CENTERS):
            a = int(f.get(p) == sign) + z[min(i, 999 - i)]
            if a:
                for t in pts:
                    arr[tuple(x + y for x, y in zip(t, p, strict=True))] += a
        assert set(arr.values()) <= {0, 1}
        groups.append({p for p, v in arr.items() if v})
    return groups


def finite_s2(a):
    return Counter((x - u, y - v, z - w) for x, y, z in a for u, v, w in a)


def cross(p, q):
    x, y, z = p
    a, b, c = q
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def winding_rank(groups):
    vectors = {v for _, w in groups for v in w}
    if not vectors:
        return 0
    u = next(iter(vectors))
    for v in vectors:
        p = cross(u, v)
        if any(p):
            return (
                3
                if any(sum(a * b for a, b in zip(p, w, strict=True)) for w in vectors)
                else 2
            )
    return 1


def profiles(pair):
    out = []
    assert pair[0] != pair[1]
    assert finite_s2(pair[0]) == finite_s2(pair[1])
    observations(N, [sum(1 << index(p, N) for p in a) for a in pair])
    for a in pair:
        edges = components(a, 2, N)
        low = components(set(POINTS) - a, n=N)
        assert len(edges) == len(low) == 1
        assert winding_rank(edges) == winding_rank(low) == 3
        faces = components(a, n=N)
        out.append((winding_rank(faces), len(faces), len(faces[0][0])))
    return out


def bound(n):
    """Width bound for side <=18, valid for arbitrarily many array coefficients."""
    assert 0 < n < 19
    k = 1
    while 9 * comb(k + 1, 2) <= (n - 1) * ((k + 1) ** 2 // 4):
        k += 1
    return k


def digits(choices):
    """Build a family member. The first sign is the least significant one."""
    options = {s: [p for p, v in small().items() if v == s] for s in (-1, 1)}
    points = {(0, 0, 0)}
    for s in reversed(choices):
        points = {
            (6 * x + a, 6 * y + b, 6 * z + c)
            for x, y, z in points
            for a, b, c in options[s]
        }
    assert len(points) == 96 ** len(choices)
    return points


def verify():
    assert [bound(n) for n in range(1, 19)] == [1] * 9 + [2] * 5 + [4, 6, 8, 18]
    f = small()
    assert all(f[flip(p)] == -v for p, v in f.items())
    results = {
        252: [(0, 45, 167), (2, 46, 166)],
        258: [(3, 41, 210), (0, 41, 176)],
        288: [(2, 70, 102), (0, 71, 99)],
        312: [(3, 67, 225), (0, 69, 207)],
    }
    for count, want in results.items():
        pair = instance(count)
        assert all(len(a) == count for a in pair)
        if count == 312:
            assert len(finite_s2(pair[0])) == 5445
        got = profiles(pair)
        assert got == want
        # The full finite autocorrelations of the two *other* phases do differ.
        a, b = [set(POINTS) - x for x in pair]
        assert finite_s2(a) != finite_s2(b)
        print(count, got)
    plus, minus = FULL_GAP
    prior = build(
        3, [int(i in plus and i != 327) - int(i in minus) for i in range(500)]
    )
    assert all(len(a) == 252 for a in prior)
    assert [v[0] for v in profiles(prior)] == [2, 0]
    # At side 10 an inverted pair attains two. Zero padding works at larger sides.
    twin = [{p for p, t in f.items() if t == s} for s in (1, -1)]
    assert finite_s2(twin[0]) == finite_s2(twin[1])
    for t in twin:
        assert len({tuple(x % 6 for x in p) for p in t}) == len(t) == 96
    assert min(twin[0]) != min(twin[1])
    four = [digits((a, b)) for a in (-1, 1) for b in (-1, 1)]
    assert len({min(t) for t in four}) == 4
    assert all(len(t) == 9216 and all(0 <= i < 64 for p in t for i in p) for t in four)
    observations(10, [sum(1 << index(p, 10) for p in a) for a in twin])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
