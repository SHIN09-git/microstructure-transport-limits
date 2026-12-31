"""Independent vertex cover by affine equations and direct box intersections."""

from itertools import combinations
from math import gcd, lcm

from grid_contacts import vertices
from optimal_ray import packed, translated_scores
from voxel_data import small


def normalized(u, a, d):
    c = gcd(u, a, d)
    return (u % a) // c, a // c, d // c


def intersections(lines, pins):
    """All intersections of x + b t = c and t = p/q with positive t."""
    for b, c in lines:
        for p, q in pins:
            yield c * q - b * p, p, q
    for (b, c), (e, f) in combinations(sorted(lines), 2):
        if e > b and f > c:
            yield c * e - f * b, f - c, e - b


def frozen(n, points, den):
    lines = {(i, x) for i in range(n + 1) for x in points}
    pins = [(den, 1), (n * den, 1)]
    return {
        normalized(u, a, d * den)
        for u, a, d in intersections(lines, pins)
        if 0 <= u < a and d * den <= a <= n * d * den
    }


def direct_cover(n):
    # First hold one fully determined family fixed, and solve all line equations
    # in the other family. Then impose two common crossings before either is fixed.
    result = set()
    for g in frozen(n, range(n + 1), 1):
        u, a, d = g
        pts = set(range(0, n * d + 1, d))
        pts.update(u + j * a for j in range(n + 1) if u + j * a <= n * d)
        for h in frozen(n, pts, d):
            result.add(tuple(sorted((g, h))))
    for i in range(1, n + 1):
        for j in range(i, n + 1):
            # Two shared knots i steps apart on one grid, j steps on the other.
            # Spacings j*t and i*t, difference i*j*t. x is a shared knot.
            lines = {
                (m * k, r)
                for m in (i, j)
                for k in range(-n, n + 1)
                for r in range(n + 1)
            }
            pins = {(w, m) for w in (1, n) for m in (i, j)}
            for x, t, d in intersections(lines, pins):
                if x < 0 or x + i * j * t > n * d or i * t < d:
                    continue
                g = normalized(x, i * t, d)
                h = normalized(x, j * t, d)
                result.add(tuple(sorted((g, h))))
    return result


def hits(n, g, d):
    # Which relative cell numbers meet each x-column, and on which intervals?
    u, a, q = g
    u *= d // q
    a *= d // q
    result = []
    for i in range(n):
        lo = i * d
        hi = lo + d
        result.append(
            [
                (j, max(lo, u + j * a), min(hi, u + (j + 1) * a))
                for j in range((lo - u) // a, (hi - u - 1) // a + 1)
            ]
        )
    return result


def audit(n, f, pairs):
    slices = [[] for _ in range(n)]
    for (i, j, k), s in f.items():
        slices[i].append((j, k, s))
    table = packed(n, f)
    checked = 0
    for g, h in pairs:
        d = lcm(g[-1], h[-1])
        scores = [[0] * (2 * n + 1) for _ in range(2 * n + 1)]
        for i, (rows, cols) in enumerate(
            zip(hits(n, g, d), hits(n, h, d), strict=True)
        ):
            for r, l1, e1 in rows:
                for c, l2, e2 in cols:
                    length = min(e1, e2) - max(l1, l2)
                    if length <= 0:
                        continue
                    for j, k, sign in slices[i]:
                        scores[j - r + n][k - c + n] += length * sign
        v, z = translated_scores(n, g, h, table)
        assert d == z and v == [t for row in scores for t in row]
        checked += len(v)
    return checked


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    for n in (2, 3, 4, 5, 10):
        pairs = set(vertices(n))
        other = direct_cover(n)
        print(
            n,
            len(pairs),
            len(other),
            len(pairs - other),
            len(other - pairs),
            flush=True,
        )
        assert pairs == other
    print("independent scores", audit(10, small(), pairs))


if __name__ == "__main__":
    check()
