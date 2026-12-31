"""Closed voxel unions and face windings. Compute ranks over the field of two elements."""

from itertools import product
from typing import NamedTuple

from fibres import cells
from finite_pairs import instance, winding_rank
from four_paths import components, high, rank_family


def layers(solid, n, periodic):
    """A cubical cell is its base vertex and the mask of its nondegenerate axes."""
    parts = [set() for _ in range(4)]
    for p in solid:
        for z in product((0, 1, 2), repeat=3):
            axes = sum(1 << j for j, t in enumerate(z) if t == 2)
            base = tuple(a + int(t == 1) for a, t in zip(p, z, strict=True))
            if periodic:
                base = tuple(x % n for x in base)
            parts[axes.bit_count()].add((base, axes))
    return [sorted(part) for part in parts]


def binary_rank(columns):
    pivots = {}
    for col in columns:
        while col:
            j = col.bit_length()
            if j not in pivots:
                pivots[j] = col
                break
            col ^= pivots[j]
    return len(pivots)


def boundary(cell, index, n, periodic):
    p, axes = cell
    col = 0
    for j in range(3):
        if axes & (1 << j):
            v = list(p)
            v[j] += 1
            if periodic:
                v[j] %= n
            sub = axes ^ (1 << j)
            col ^= 1 << index[p, sub]
            col ^= 1 << index[tuple(v), sub]
    return col


class Invariants(NamedTuple):
    counts: tuple
    betti: tuple


def homology(solid, n, periodic=True):
    parts = layers(solid, n, periodic)
    f = tuple(map(len, parts))
    ranks = [0]
    prev = [0] * f[0]
    for i in range(1, 4):
        pos = {t: j for j, t in enumerate(parts[i - 1])}
        cols = [boundary(t, pos, n, periodic) for t in parts[i]]
        for col in cols:
            residual = 0
            while col:
                j = col.bit_length() - 1
                residual ^= prev[j]
                col ^= 1 << j
            assert residual == 0  # boundary of a boundary
        ranks.append(binary_rank(cols))
        prev = cols
    ranks.append(0)
    betti = tuple(f[i] - ranks[i] - ranks[i + 1] for i in range(4))
    assert sum((-1) ** i * (f[i] - betti[i]) for i in range(4)) == 0
    return Invariants(f, betti)


def complementary(mask, n):
    assert mask
    groups = components(mask, n=n)
    cols = [
        sum((a % 2) << i for i, a in enumerate(v)) for _, winds in groups for v in winds
    ]
    r = binary_rank(cols)
    low = homology(set(cells(n)) - mask, n)
    assert r == len(groups) + 2 - low.betti[2]
    return r, winding_rank(groups), low


def double_loop():
    """Two x tracks exchanged in one circuit. There is no odd x winding."""
    a = set()
    for x in range(10):
        if x == 2:
            for y in range(2, 7):
                a.update([(x, y, 2), (x, y, 6)])
        elif x == 7:
            for z in range(2, 7):
                a.update([(x, 2, z), (x, 6, z)])
        elif 2 < x < 7:
            a.update([(x, 6, 2), (x, 2, 6)])
        else:
            a.update([(x, 2, 2), (x, 6, 6)])
    return a


def verify():
    assert homology(set(cells(2)), 2).betti == (1, 3, 3, 1)
    assert homology(set(cells(2)), 2, False).betti == (1, 0, 0, 0)
    for i in range(1, 256):
        complementary({t for j, t in enumerate(cells(2)) if i >> j & 1}, 2)
    print("all 255 nonempty marked subsets at n=2")
    loop = double_loop()
    g = components(loop, n=10)
    assert len(loop) == 36 and len(g) == 1 and g[0][1] == {(-2, 0, 0), (2, 0, 0)}
    r, rank, low = complementary(loop, 10)
    assert (r, rank, low.betti[2]) == (0, 1, 3)
    print("double loop, winding rank mod 2 and over Q", r, rank)
    for j, mask in enumerate(instance(258)):
        finite = homology(mask, 11, False)
        periodic = homology(mask, 11)
        assert finite == ((856, 1969, 1303, 258), (1, 69, 0, 0))
        assert periodic == ((814, 1936, 1297, 258), (1, 84, 0, 0))
        r, rank, low = complementary(mask, 11)
        assert rank == r == [3, 0][j]
        assert low.betti == [(1, 6, 40, 0), (1, 5, 43, 0)][j]
        print("258 high", finite, periodic)
        print("periodic low", low, "winding rank", rank)
    for i, a in enumerate(rank_family()):
        r, rank, low = complementary(high(a), 12)
        assert r == rank == i
        print(f"R{i}", low.betti, "rank", rank)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
