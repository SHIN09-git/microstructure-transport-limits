"""Full histogram at volumes 252 and 258, using the integer slack in finite_min.json.

Requires NumPy and Numba. Search logic uses arbitrary-precision integers.
Compiled loops test binary arrays and traverse their six-neighbour graphs.
"""

from collections import Counter
from itertools import combinations, product
from math import prod

import numpy as np
from numba import njit

from fibres import index
from finite_min import CERT, rows, triangle
from finite_pairs import POINTS, N, shifts
from minimum_ranks import elimination, options
from voxel_data import small


def split(table, slack):
    """Fix the row on each supporting hyperplane up to a total slack of 1 or 3."""
    assert slack in (1, 3) and triangle() == -6
    prices = dict(CERT["triangle"])
    assert all(w < 0 or table[i][1] == table[i][2] for i, w in prices.items())
    active = [i for i, w in prices.items() if table[i][1] != table[i][2]]
    singles = [i for i in active if prices[i] == -1]
    doubles = [i for i in active if prices[i] == -2]
    assert all(prices[i] != -3 for i in active)
    cases = list(combinations(singles, slack))
    if slack == 3:
        cases += list(product(singles, doubles))
    rhs = np.zeros((len(table), len(cases)), dtype=object)
    for j, case in enumerate(cases):
        for i in case:
            rhs[i, j] = 1
    data = [
        (dict(Counter(r)), rhs[i] + a, 0 if i in prices else b - a)
        for i, (r, a, b) in enumerate(table)
    ]
    pivots, tail, checks = elimination(data)
    valid = np.ones(len(cases), dtype=bool)
    for v, width in checks:
        valid &= (v <= 0) & (v >= -width)
    count = int(valid.sum())
    assert (len(cases), count) == ((10, 3) if slack == 1 else (1900, 493))

    # Use common elimination pivots for every right hand side. Back substitution
    # produces a map from one case and the residual variables to all 500 sites.
    free = sorted({i for row, _, _ in tail for i in row})
    assert set(free) == set(range(500)) - {i for i, _, _, _ in pivots}
    transform = np.zeros((500, count + len(free)), dtype=object)
    for j, i in enumerate(free):
        transform[i, count + j] = 1
    for i, s, b, row in reversed(pivots):
        for k, c in row.items():
            transform[i] -= s * c * transform[k]
        transform[i, :count] += s * b[valid]
    delta = np.zeros((N**3, count + len(free)), dtype=object)
    for i, (row, _, _) in enumerate(table):
        for k in row:
            delta[i] += transform[k]
    assert np.max(np.abs(delta)) < 10**4
    return (
        count,
        [(r, a[valid], width) for r, a, width in tail],
        np.array(delta, dtype=np.int64).T,
        {k: j + count for j, k in enumerate(free)},
    )


def partition(tail):
    pending = list(tail)
    while pending:
        component = [pending.pop()]
        cols = set(component[0][0])
        while True:
            keep = []
            before = len(component)
            for row in pending:
                if cols.isdisjoint(row[0]):
                    keep.append(row)
                else:
                    component.append(row)
                    cols.update(row[0])
            pending = keep
            if len(component) == before:
                break
        yield sorted(cols), component


def blocks(groups, j, delta, loc):
    """Independent sets of variables, combined by Cartesian products."""
    base = delta[j].copy()
    parts = []
    for ids, component in groups:
        data = [(row, a[j], a[j] + width) for row, a, width in component]
        values = list(options(data))
        if not values:
            return None
        assert all(len(z) == len(ids) for z in values)
        y = np.array([[z[t] for t in ids] for z in values], dtype=np.int64)
        # At most 500 terms per dot product, entries strictly below 10^4.
        assert np.max(np.abs(y)) < 10**4
        add = y @ delta[[loc[i] for i in ids]]
        if len(add) == 1:
            base += add[0]
        else:
            parts.append(add)
    if not parts:
        parts = [np.zeros_like(base)[None, :]]
    sizes = np.array([len(q) for q in parts], dtype=np.int64)
    changes = np.vstack(parts)
    assert max(abs(base)) < 1000 and np.max(np.abs(changes)) < 1000
    return base.astype(np.int32), sizes, changes.astype(np.int32)


DIRS = np.vstack((np.eye(3, dtype=np.int32), -np.eye(3, dtype=np.int32)))
NEAR = np.ravel_multi_index(
    ((np.array(POINTS)[:, None, :] + DIRS) % N).transpose(2, 0, 1), (N,) * 3
)


@njit
def rankcheck(x):
    seen = np.zeros(N**3, np.int8)
    queue = np.empty(N**3, np.int32)
    loc = np.zeros((N**3, 3), np.int32)
    basis = np.zeros((3, 3), np.int32)
    k = 0
    comp = 0
    for p in range(N**3):
        if not x[p] or seen[p]:
            continue
        comp += 1
        seen[p] = 1
        queue[0] = p
        start = 0
        end = 1
        while start < end:
            a = queue[start]
            start += 1
            for j in range(6):
                b = NEAR[a, j]
                if not x[b]:
                    continue
                if not seen[b]:
                    seen[b] = 1
                    queue[end] = b
                    end += 1
                    for l in range(3):
                        loc[b, l] = loc[a, l] + DIRS[j, l]
                elif k < 3:
                    d0 = loc[b, 0] - loc[a, 0] - DIRS[j, 0]
                    d1 = loc[b, 1] - loc[a, 1] - DIRS[j, 1]
                    d2 = loc[b, 2] - loc[a, 2] - DIRS[j, 2]
                    if not (d0 or d1 or d2):
                        continue
                    if k == 0:
                        basis[0, 0] = d0
                        basis[0, 1] = d1
                        basis[0, 2] = d2
                        k = 1
                    elif k == 1:
                        u = basis[0, 1] * d2 - basis[0, 2] * d1
                        v = basis[0, 2] * d0 - basis[0, 0] * d2
                        w = basis[0, 0] * d1 - basis[0, 1] * d0
                        if u or v or w:
                            basis[1, 0] = u
                            basis[1, 1] = v
                            basis[1, 2] = w
                            k = 2
                    else:
                        if basis[1, 0] * d0 + basis[1, 1] * d1 + basis[1, 2] * d2:
                            k = 3
    return k, comp


@njit
def count_pairs(base, sizes, changes, x, y, volume, total):
    pairs = np.zeros((4, 4), dtype=np.int64)
    equal_components = 0
    for z in range(total):
        u = z
        correction = base.copy()
        first = 0
        for size in sizes:
            row = first + u % size
            for i in range(N**3):
                correction[i] += changes[row, i]
            first += size
            u //= size
        a = correction + x
        b = correction + y
        assert a.min() == b.min() == 0 and a.max() == b.max() == 1
        assert a.sum() == b.sum() == volume
        r, c = rankcheck(a)
        s, d = rankcheck(b)
        pairs[r, s] += 1
        if abs(r - s) == 3 and c == d:
            equal_components += 1
    return pairs, equal_components


def verify(slack):
    volume = 249 + 3 * slack
    n, tail, delta, loc = split(rows(3), slack)
    groups = list(partition(tail))
    x, y = [np.zeros(N**3, np.int32) for _ in range(2)]
    for p, v in small().items():
        for t in shifts(3):
            pos = tuple(a + b for a, b in zip(p, t, strict=True))
            (x if v > 0 else y)[index(pos, N)] += 1
    histogram = np.zeros((4, 4), dtype=np.int64)
    occupied = 0
    same = 0
    for j in range(n):
        data = blocks(groups, j, delta, loc)
        if data is None:
            continue
        occupied += 1
        total = prod(map(int, data[1]))
        assert 0 < total < 10**6
        counts, amount = count_pairs(*data, x, y, volume, total)
        assert counts.sum() == total
        histogram += counts
        same += amount
    if slack == 1:
        assert (occupied, same) == (3, 0)
        expected = [
            [6, 159, 150, 0],
            [159, 429, 354, 0],
            [150, 354, 426, 0],
            [0, 0, 0, 0],
        ]
    else:
        assert (occupied, same) == (490, 5946)
        expected = [
            [4449, 59229, 70812, 17110],
            [59229, 192522, 197625, 39503],
            [70812, 197625, 335034, 103737],
            [17110, 39503, 103737, 85071],
        ]
    assert histogram.tolist() == expected
    print(
        "volume",
        volume,
        "pairs",
        histogram.sum(),
        "nonempty branches",
        occupied,
        flush=True,
    )
    print(histogram, flush=True)
    print("rank gap 3 and equal face component counts", same, flush=True)
    return histogram


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify(1)
    verify(3)
