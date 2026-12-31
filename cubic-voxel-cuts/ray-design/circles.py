"""Necessary equal-magnitude tests for n=12. All arithmetic in Z[sqrt(3)]."""

from itertools import combinations

from fibres import cells, patterns, quotients, supports, table
from voxel_data import DIRECTIONS


def active():
    """One representative per conjugate pair of nonzero F evaluations."""
    for t in cells(12):
        if t >= tuple(-i % 12 for i in t):
            continue
        if all(sum(i * j for i, j in zip(t, d, strict=True)) % 12 for d in DIRECTIONS):
            yield t


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def values(qs, t):
    # (2*cos(pi*k/6), 2*sin(pi*k/6)) written in the basis 1,sqrt(3).
    u = (2, 0, 1, 0, -1, 0, -2, 0, -1, 0, 1, 0)
    v = (0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1)
    taps = []
    for p in cells(3):
        k = dot(p, t) % 12
        taps.append((u[k], v[k], u[k - 3], v[k - 3]))
    out = []
    for coeff in qs:
        x = y = r = s = 0
        for j, a in coeff:
            X, Y, R, S = taps[j]
            x += a * X
            y += a * Y
            r += a * R
            s += a * S
        if x or y or r or s:
            out.append(
                (x, y, r, s, x * x + r * r + 3 * (y * y + s * s), 2 * (x * y + r * s))
            )
        else:
            out.append(None)
    return out


def wedge(a, b):
    x, y, r, s, _, _ = a
    u, v, w, z, _, _ = b
    return x * w - r * u + 3 * (y * z - s * v), x * z + y * w - r * v - s * u


def collinear(a, b):
    return a is not None and b is not None and a != b and wedge(a, b) == (0, 0)


def consistent(a, b, c):
    if a is None or b is None or c is None or a == b or b == c or c == a:
        return True  # distinct nonzero pairs tested separately
    p = r = 0
    for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
        h, k = wedge(x, y)
        p += h * z[4] + 3 * k * z[5]
        r += h * z[5] + k * z[4]
    return p == 0 and r == 0


def candidates():
    qs = sorted(quotients(3))
    cols = table(3)
    masks = [supports(q, cols) for q in qs]
    sets = [[], [], []]
    for choice, _, _ in patterns(masks):
        if 2 <= len(choice) <= 4:
            sets[len(choice) - 2].append(choice)
    pairs, trips, quads = sets
    assert (len(pairs), len(trips), len(quads)) == (19716, 68619, 100362)
    sparse = [[(i, a) for i, a in enumerate(q) if a] for q in qs]
    points = list(active())
    assert len(points) == 216
    for t in points:
        v = values(sparse, t)
        pairs = [(i, j) for i, j in pairs if not collinear(v[i], v[j])]
        trips = [(i, j, k) for i, j, k in trips if consistent(v[i], v[j], v[k])]
    allowed = set(pairs)
    trips = [
        triple
        for triple in trips
        if all(pair in allowed for pair in combinations(triple, 2))
    ]
    possible = set(trips)
    quads = [q for q in quads if all(t in possible for t in combinations(q, 3))]
    print("circle-compatible patterns for k=3,4,5", len(pairs), len(trips), len(quads))
    assert (len(pairs), len(trips), len(quads)) == (5068, 240, 0)
    return [((0,) * 27, qs[i], qs[j], qs[k]) for i, j, k in trips]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    candidates()
