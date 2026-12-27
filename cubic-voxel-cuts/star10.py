"""Search for insulating trial fields. All feasibility checks are in reverse_zero10."""

import numpy as np
from itertools import product
from numba import njit

bits = list(product([0, 1], repeat=3))


def nodes(h, dual):
    """Shared faces in hybrid RT0. Split vertex stars in Q1 using face connectivity."""
    n = len(h)
    ids = np.arange(n**3, dtype=np.int32).reshape(h.shape)
    if dual:
        return np.ascontiguousarray(
            np.array([3 * np.roll(ids, i, axis=k)[h] + k for k in range(3) for i in [1, 0]]).T
        ), 3 * n**3
    code = sum(np.roll(h, b, (0, 1, 2)).astype(np.uint8) * (1 << i) for i, b in enumerate(bits))
    tab = np.zeros((256, 8), dtype=np.int32)
    for c in range(256):
        for i in range(8):
            if not (c >> i) & 1:
                continue
            group = [i]
            for t in group:
                for j in [t ^ 1, t ^ 2, t ^ 4]:
                    if (c >> j) & 1 and j not in group:
                        group.append(j)
            tab[c, i] = min(group)
    out = np.empty((h.sum(), 8), dtype=np.int32)
    for i, b in enumerate(bits):
        z = np.roll(ids, tuple(-j for j in b), (0, 1, 2))[h]
        out[:, i] = 8 * z + tab[code.ravel()[z], i]
    index = np.zeros(n**3 * 8, dtype=np.int32)
    index[out] = 1
    np.cumsum(index, out=index)
    return index[out] - 1, index[-1]


@njit
def op(index, v, aff, dual):
    y = np.zeros_like(v)
    for ix in index:
        if dual:
            l0 = v[ix[0]] - aff * 0.5
            r0 = v[ix[1]] + aff * 0.5
            l1 = v[ix[2]]
            r1 = v[ix[3]]
            l2 = v[ix[4]]
            r2 = v[ix[5]]
            t = l0 + r0 + l1 + r1 + l2 + r2
            y[ix[0]] += 4 * l0 + 2 * r0 - t
            y[ix[1]] += 2 * l0 + 4 * r0 - t
            y[ix[2]] += 4 * l1 + 2 * r1 - t
            y[ix[3]] += 2 * l1 + 4 * r1 - t
            y[ix[4]] += 4 * l2 + 2 * r2 - t
            y[ix[5]] += 2 * l2 + 4 * r2 - t
        else:
            x0, x1, x2, x3 = v[ix[0]], v[ix[1]], v[ix[2]], v[ix[3]]
            x4, x5, x6, x7 = v[ix[4]] + aff, v[ix[5]] + aff, v[ix[6]] + aff, v[ix[7]] + aff
            y[ix[0]] += 4 * x0 - (x3 + x5 + x6 + x7)
            y[ix[1]] += 4 * x1 - (x2 + x4 + x6 + x7)
            y[ix[2]] += 4 * x2 - (x1 + x4 + x5 + x7)
            y[ix[3]] += 4 * x3 - (x0 + x4 + x5 + x6)
            y[ix[4]] += 4 * x4 - (x1 + x2 + x3 + x7)
            y[ix[5]] += 4 * x5 - (x0 + x2 + x3 + x6)
            y[ix[6]] += 4 * x6 - (x0 + x1 + x3 + x5)
            y[ix[7]] += 4 * x7 - (x0 + x1 + x2 + x4)
    return y


def solve(h, dual, tol=2.0e-7):
    ix, size = nodes(h, dual)
    mult = 1 / np.maximum(1, np.bincount(ix.ravel(), minlength=size))
    x = np.zeros(size)
    b = -op(ix, x, 1.0, dual)
    r = b.copy()
    p = mult * r
    s0 = s = p @ r
    for it in range(5000):
        z = op(ix, p, 0.0, dual)
        step = s / (p @ z)
        x += step * p
        r -= step * z
        z = mult * r
        ns = z @ r
        if ns < s0 * tol**2:
            break
        p = z + (ns / s) * p
        s = ns
    return ix, x
