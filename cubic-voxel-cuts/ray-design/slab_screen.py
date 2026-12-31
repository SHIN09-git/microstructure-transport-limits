"""Integer interval pruning for the side-11 and quartet ray bounds.

The optional full proof uses NumPy and Numba. Only scaled integers occur in
the pruning decisions. The remaining whole polygon pairs go to exact clipping.
"""

from itertools import product
from math import gcd, isqrt, lcm
from typing import NamedTuple

import numpy as np
from numba import njit

from fibres import quotients, supports, table

N = 11
DEPTH = 22
S = lcm(*range(1, 12)) << DEPTH
BINS = 512


class Section(NamedTuple):
    polygon: list
    sequence: tuple
    shift: int
    before: list
    after: list


def clip(poly, k, j):
    """Cut (u,a) by u + k*a = j. Points are homogeneous integer triples."""
    values = [u + k * a - j * d for u, a, d in poly]
    if min(values) >= 0:
        return [], poly
    if max(values) <= 0:
        return poly, []
    lo = []
    hi = []
    for i, (p, x) in enumerate(zip(poly, values, strict=True)):
        if x * values[i - 1] < 0:
            q = [
                abs(x) * a + abs(values[i - 1]) * b
                for a, b in zip(poly[i - 1], p, strict=True)
            ]
            h = gcd(*q)
            v = tuple(t // h for t in q)
            lo.append(v)
            hi.append(v)
        if x <= 0:
            lo.append(p)
        if x >= 0:
            hi.append(p)
    return lo, hi


def partitions(n=N):
    """Record which unit x slabs contain transverse crossings, in order."""

    def visit(poly, seq):
        k = len(seq)
        for j in range(seq[-1] + 1 if seq else 0, n):
            part, poly = clip(poly, k, j + 1)
            if part:
                yield from visit(part, seq + (j,))
            if not poly:
                return
        yield poly, seq

    yield from visit([(0, 1, 1), (1, 1, 1), (n, n, 1), (0, n, 1)], ())


def sections(n=N):
    # n is an exterior sentinel padded with zero coefficients.
    def voxel(i):
        return i if 0 <= i < n else n

    for poly, seq in partitions(n):
        assert seq
        for shift in range(1 - len(seq), n + 1):
            x = shift - 1
            low = []
            high = []
            for i in range(n):
                low.append(voxel(x))
                x += int(i in seq)
                high.append(voxel(x))
            yield Section(poly, seq, shift, low, high)


def tensor():
    cols = table(2)
    rows = sorted(
        [supports(q, cols) for q in quotients(2)], key=lambda row: row[0].bit_count()
    )
    assert len(rows) == 31
    result = np.zeros((N, N + 1, N + 1, len(rows)), np.int64)
    for i, j, k in product(range(N), repeat=3):
        u = 1 << ((i * N + j) * N + k)
        for r, (x, y) in enumerate(rows):
            result[i, j, k, r] = int(bool(x & u)) - int(bool(y & u))
    return result


def inputs(planes, target=(89, 81)):
    n = len(planes[0].before)
    assert n in (11, 12)
    num, den = target
    pmax = max(len(p.polygon) for p in planes)
    vertices = np.zeros((len(planes), pmax, n + 1), np.int64)
    lengths = np.array([len(p.polygon) for p in planes], np.int64)
    bands = np.empty((len(planes), 2, n + 1), np.int64)
    for i, p in enumerate(planes):
        for j, (u, a, d) in enumerate(p.polygon):
            assert (S >> DEPTH) % d == 0
            vertices[i, j, n] = a * (S // d)
            for k, t in enumerate(p.sequence):
                vertices[i, j, t] = (u + k * a - t * d) * (S // d)
        points = vertices[i, : lengths[i]]
        bands[i, 0] = points.min(axis=0)
        bands[i, 1] = points.max(axis=0)
    assert np.all((0 <= bands[:, :, :n]) & (bands[:, :, :n] <= S))
    assert np.all((S <= bands[:, :, n]) & (bands[:, :, n] <= n * S))
    assert all(3 <= size <= pmax for size in lengths)
    ids = np.array([[p.before, p.after] for p in planes], np.int64)
    # Round slopes UP, then round the necessary axial length DOWN.
    targets = np.array(
        [
            [
                isqrt(S * S * num * BINS**2 // (den * (BINS**2 + i * i + j * j)))
                for j in range(BINS + 1)
            ]
            for i in range(BINS + 1)
        ],
        np.int64,
    )
    return vertices, lengths, bands, ids, targets


@njit
def interval(a, b, c, d, l, r, u, v):
    if a == b == c == d:
        return S * a, S * a
    low = 2 * S
    high = -2 * S
    for x in (l, r):
        for y in (u, v):
            z = (
                min(x, y) * a
                + max(0, x - y) * b
                + max(0, y - x) * c
                + (S - max(x, y)) * d
            )
            low = min(low, z)
            high = max(high, z)
    if max(l, u) < min(r, v):
        for x in (max(l, u), min(r, v)):
            z = x * a + (S - x) * d
            low = min(low, z)
            high = max(high, z)
    return low, high


@njit
def reject(M, ids, targets, t, r, Y, Z):
    n = len(M)
    a = (BINS * S + Y[0, n] - 1) // Y[0, n]
    b = (BINS * S + Z[0, n] - 1) // Z[0, n]
    goal = targets[a, b]
    for w in range(M.shape[-1]):
        low = 0
        high = 0
        for i in range(n):
            y = ids[t, 0, i]
            u = ids[t, 1, i]
            z = ids[r, 0, i]
            v = ids[r, 1, i]
            left, right = interval(
                M[i, y, z, w],
                M[i, y, v, w],
                M[i, u, z, w],
                M[i, u, v, w],
                Y[0, i],
                Y[1, i],
                Z[0, i],
                Z[1, i],
            )
            low += left
            high += right
        if max(-low, high) <= goal:
            return True
    return False


@njit
def ranges(triangle, box):
    n = triangle.shape[1] - 1
    for i in range(n + 1):
        box[0, i] = min(triangle[0, i], triangle[1, i], triangle[2, i])
        box[1, i] = max(triangle[0, i], triangle[1, i], triangle[2, i])
    best = -1
    key = 0
    for k in range(3):
        other = (k + 1) % 3
        score = abs(triangle[k, n] - triangle[other, n])
        for i in range(n):
            score += 3 * abs(triangle[k, i] - triangle[other, i])
        if score > best:
            best = score
            key = k
    return best, key


@njit
def screen(M, V, sizes, bands, ids, targets):
    n = len(M)
    stack = np.empty((DEPTH + 2, 2, 3, n + 1), np.int64)
    depths = np.empty(DEPTH + 2, np.int64)
    boxes = np.empty((2, 2, n + 1), np.int64)
    survivors = []
    unpruned = 0
    tests = 0
    for t in range(len(V)):
        for r in range(t, len(V)):
            if reject(M, ids, targets, t, r, bands[t], bands[r]):
                continue
            unpruned += 1
            keep = False
            for j in range(1, sizes[t] - 1):
                if keep:
                    break
                for k in range(1, sizes[r] - 1):
                    if keep:
                        break
                    for side in range(2):
                        idx = t if not side else r
                        offset = j if not side else k
                        for point in range(3):
                            vertex = 0 if not point else offset + point - 1
                            for i in range(n + 1):
                                stack[0, side, point, i] = V[idx, vertex, i]
                    depths[0] = 0
                    top = 0
                    while top >= 0:
                        tests += 1
                        depth = depths[top]
                        g, u = ranges(stack[top, 0], boxes[0])
                        h, v = ranges(stack[top, 1], boxes[1])
                        if reject(M, ids, targets, t, r, boxes[0], boxes[1]):
                            top -= 1
                            continue
                        if depth == DEPTH:
                            keep = True
                            break
                        for side in range(2):
                            for p in range(3):
                                for i in range(n + 1):
                                    stack[top + 1, side, p, i] = stack[top, side, p, i]
                        side = 0 if g > h else 1
                        p = u if side == 0 else v
                        q = (p + 1) % 3
                        for i in range(n + 1):
                            mid = (stack[top, side, p, i] + stack[top, side, q, i]) // 2
                            stack[top, side, p, i] = mid
                            stack[top + 1, side, q, i] = mid
                        depths[top] = depths[top + 1] = depth + 1
                        top += 1
            if keep:
                survivors.append((t, r))
    return unpruned, tests, survivors


if __name__ == "__main__":
    rows = list(sections())
    a, b, left = screen(tensor(), *inputs(rows))
    print(len(rows), a, b, len(left))
