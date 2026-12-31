"""Largest single-line discrepancy for 10-cubed binary projection twins."""

from fractions import Fraction as F
from itertools import permutations, product
from math import lcm

from grid_contacts import knots, vertices
from voxel_data import DIRECTIONS, all_lines, material, small


def bins(n, g, h):
    """Return (column, relative y, relative z, integer length) and denominator."""
    d = lcm(g[2], h[2])
    y = {t * (d // g[2]) for t in knots(n, g)}
    z = {t * (d // h[2]) for t in knots(n, h)}
    iy = iz = -1
    low = 0
    path = []
    for end in sorted(y | z | set(range(0, n * d + 1, d))):
        if end > low:
            path.append((low // d, iy, iz, end - low))
        iy += end in y
        iz += end in z
        low = end
    assert sum(row[-1] for row in path) == n * d
    return path, d


def translated_scores(n, g, h, table):
    """All integer shifts at once. The input positions already include +n."""
    stride = 2 * n + 1
    v = [0] * (stride * stride)
    path, d = bins(n, g, h)
    for x, y, z, w in path:
        assert -1 <= y < n and -1 <= z < n
        k = y * stride + z
        for pos, s in table[x]:
            v[pos - k] += s * w
    return v, d


def packed(n, f):
    table = [[] for _ in range(n)]
    for (i, j, k), v in f.items():
        assert 0 <= i < n and 0 <= j < n and 0 <= k < n
        table[i].append(((j + n) * (2 * n + 1) + k + n, v))
    return table


def symmetries(n, f):
    """Check the reductions, including sign flips on axis permutations."""
    line = ((0, 3, 4), (10, 6, 7))
    images = set()
    for p in permutations(range(3)):
        for reflection in product((0, 1), repeat=3):

            def transform(q, extent, axes=p, r=reflection):
                return tuple(
                    extent - q[i] if b else q[i] for i, b in zip(axes, r, strict=True)
                )

            signs = {v * f.get(transform(q, n - 1), 0) for q, v in f.items()}
            assert signs in ({1}, {-1})
            images.add(tuple(sorted(transform(q, n) for q in line)))
    return images


def solve(n, f, pairs):
    stride = 2 * n + 1
    table = packed(n, f)
    best = F(0)
    holders = []
    for g, h in pairs:
        v, d = translated_scores(n, g, h, table)
        m = max(max(v), -min(v))
        fac = (1 + F(g[2], g[1]) ** 2 + F(h[2], h[1]) ** 2) / d**2
        value = fac * m**2
        if value > best:
            best = value
            holders = []
        if value == best:
            holders.extend(
                (g, h, j // stride - n, j % stride - n, F(score, d))
                for j, score in enumerate(v)
                if abs(score) == m
            )
    return best, holders


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    n = 10
    f = small()
    all_lines(f, DIRECTIONS)
    assert len(symmetries(n, f)) == 24
    pairs = vertices(n, verbose=True)
    assert len(pairs) == 15181
    assert max(lcm(g[2], h[2]) for g, h in pairs) == 72
    best, holders = solve(n, f, pairs)
    winner = (0, 10, 3)
    assert best == F(1062, 25)
    assert holders == [(winner, winner, 3, 4, F(6)), (winner, winner, 4, 3, F(-6))]
    print("cover size", len(pairs), "grid pairs, maximum squared chord gap", best)
    print("winners", holders)
    path, d = bins(n, winner, winner)
    a, b = material("iso10")

    def signal(mask):
        return F(sum(w for x, y, z, w in path if (x, y + 3, z + 4) in mask), d)

    assert (signal(a), signal(b)) == (7, 1)
    print("iso10 axial lengths", signal(a), signal(b), "multiply both by sqrt(118)/10")
    print("24 distinct unoriented lines by cube symmetry.")


if __name__ == "__main__":
    check()
