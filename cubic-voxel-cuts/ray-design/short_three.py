"""Periodic triple correlations for the 13-view problem through side 11."""

from collections import Counter, deque
from itertools import product
from math import comb

from fibres import cells, quotients, supports, table
from same_pairs import shifted
from voxel_data import DIRECTIONS

BASIS = ((1, 2, 4), (1, 2, 5), (1, 3, 5))


def plus(a, b, n):
    return tuple((x + y) % n for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def frequencies(n):
    assert n in (10, 11)
    qs = list(quotients(n - 9))
    if n == 10:
        assert qs == [(1,)]
    else:
        # At any frequency, evaluating Q groups its integer coefficients into
        # 11 bins. Vanishing requires every bin to have the same sum.
        assert len(qs) == 31 and all(sum(q) % 11 for q in qs)
    return {k for k in cells(n) if all(dot(k, d) % n for d in DIRECTIONS)}


def generate(n):
    """Fourier support of A-B. Derive all phases using only sums inside it."""
    s = frequencies(n)
    assert len(s) == {10: 192, 11: 240}[n] and set(BASIS) <= s
    labels = {}
    todo = deque()
    for i, p in enumerate(BASIS):
        for t in (-1, 1):
            x = tuple(t * k % n for k in p)
            labels[x] = tuple(t * int(i == j) for j in range(3))
            todo.append(x)
    relations = set()
    while todo:
        x = todo.popleft()
        for y in tuple(labels):
            z = plus(x, y, n)
            if z not in s:
                continue
            a = tuple(u + v for u, v in zip(labels[x], labels[y], strict=True))
            if z not in labels:
                labels[z] = a
                todo.append(z)
            else:
                r = tuple(u - v for u, v in zip(labels[z], a, strict=True))
                relations.add(max(r, tuple(-v for v in r)))
    assert set(labels) == s
    for i in range(3):
        assert tuple(n * int(i == j) for j in range(3)) in relations
    for k, coeff in labels.items():
        assert tuple(dot(col, coeff) % n for col in zip(*BASIS, strict=True)) == k
    assert cells_remaining(n, s) == ({(5, 5, 5)} if n == 10 else set())
    return s


def cells_remaining(n, s):
    return set(cells(n)) - {plus(k, l, n) for k, l in product(s, repeat=2)}


def integrate(g, cycles):
    """Solve A(p)-A(p-t)=g(p) in zeroes and ones, on cycles of p -> p+t."""
    fixed = free = 0
    for cycle in cycles:
        a = lo = hi = mass = 0
        for j in cycle:
            a += g[j]
            hi = max(hi, a)
            lo = min(lo, a)
            if hi - lo > 1:
                return None
            mass += a
        if a:
            return None
        if hi > lo:
            fixed += mass - len(cycle) * lo
        else:
            free += 1
    return fixed, free


def census(n):
    s = generate(n)
    points = cells(n)
    cols = table(n - 9)
    differences = []
    for q in quotients(n - 9):
        x, y = supports(q, cols)
        differences.append([(x >> i & 1) - (y >> i & 1) for i in range(n**3)])
    hist = Counter()
    moves = Counter()
    for i, t in enumerate(points):
        if any(dot(t, k) % n == 0 for k in s):
            continue
        step = shifted(n, points, i)
        seen = set()
        cycles = []
        for j in range(n**3):
            if j in seen:
                continue
            row = []
            p = j
            while p not in seen:
                seen.add(p)
                row.append(p)
                p = step[p]
            assert p == j and len(row) == n
            cycles.append(row)
        for j, g in enumerate(differences):
            info = integrate(g, cycles)
            if info is not None:
                fixed, free = info
                hist[fixed, free] += 1
                moves[j] += 1
    assert hist == ({(320, 36): 6} if n == 10 else {(352, 57): 54, (396, 49): 96})
    assert len(moves) == (1 if n == 10 else 9)
    print(n, "types with translations", len(moves), sum(moves.values()), hist)
    total = Counter()
    for (v, k), num in hist.items():
        for j in range(k + 1):
            total[v + n * j] += num * comb(k, j)
    assert all(total[v] == total[n**3 - v] for v in total)
    assert total.total() == (412316860416 if n == 10 else 7836263351624663040)
    print("unordered pairs", total.total(), "minimum volume", min(total))
    return hist, total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    for n in (10, 11):
        census(n)
