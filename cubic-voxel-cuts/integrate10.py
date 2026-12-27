"""Exact cell integrals of integer Q1 gradients and solenoidal RT0 fields."""
from fractions import Fraction as F
import numpy as np
from check10 import material, scalar_symmetry

D = 32768


def integer(x):
    v = np.rint(x*D)
    assert np.all(np.isfinite(v)) and np.max(np.abs(v)) <= 2**30
    return v.astype(np.int64)


def solenoidal(data):
    q, mean = map(integer, data)
    v = []
    for k in range(3):
        l, r = (k+1) % 3, (k+2) % 3
        v.append(mean[k] + q[r] - np.roll(q[r], 1, l)
                 - q[l] + np.roll(q[l], 1, r))
    assert not np.any(sum(j-np.roll(j, 1, k) for k, j in enumerate(v)))
    return v


def add(out, select, fields, start, weight):
    """Block dot products fit signed int64. All later sums use Python ints."""
    x = np.stack([f.ravel() for f in fields])
    assert x.dtype == np.int64 and x.min() >= -2**23 and x.max() <= 2**23
    stop = start+len(fields)
    for i in range(0, x.shape[1], 32768):
        t = x[:, i:i+32768]
        # Each sum of absolute products <= 2**(15+2*23) = 2**61.
        full = (t@t.T).astype(object)
        hi = t[:, select[i:i+32768]]
        high = (hi@hi.T).astype(object)
        out[0, start:stop, start:stop] += weight*high
        out[1, start:stop, start:stop] += weight*(full-high)


def components(u, k):
    """4 times the coefficients in basis 1,s,t,st on the transverse square."""
    s, t = (k+1) % 3, (k+2) % 3
    a = np.roll(u, -1, k)-u
    b = np.roll(a, -1, s)
    c, d = np.roll(a, -1, t), np.roll(b, -1, t)
    return a+b+c+d, b+d-a-c, c+d-a-b, a+d-b-c


def gram(sample, m, potentials, streams):
    """Return high and low contributions to <field_i,field_j> in the whole cell.

    Field order is e_x, gradients, fluxes. Geometry is read anew from the mask.
    """
    if not __debug__:
        raise RuntimeError("Run without -O.")
    mask = material("iso10")[sample]
    scalar_symmetry(mask)
    assert len(mask) == 436
    high = np.zeros((10,)*3, dtype=bool)
    for x, y, z in mask:
        high[x,y,z] = True
    for k in range(3):
        high = np.repeat(high, m, axis=k)
    select = high.ravel()
    u = [integer(p) for p in potentials]
    v = [solenoidal(q) for q in streams]
    assert all(a.shape == high.shape for a in u+[j for field in v for j in field])
    first = len(u)+1
    dim = first+len(v)
    out = np.zeros((2, dim, dim), dtype=object)
    for k in range(3):
        groups = [components(p, k) for p in u]
        means = [np.full(high.shape, 4*D if k == 0 else 0, dtype=np.int64)]
        means.extend(g[0] for g in groups)
        for idx, w in enumerate((3, 3, 1), start=1):
            if groups:
                add(out, select, [g[idx] for g in groups], 1, w)
        del groups
        slopes = []
        for j in v:
            left = np.roll(j[k], 1, k)
            means.append(2*(j[k]+left))
            slopes.append(2*(j[k]-left))
        if slopes:
            add(out, select, slopes, first, 3)
        add(out, select, means, 0, 9)
    assert all(type(t) is int for t in out.flat)
    both = out*F(1, 144*D**2*high.size)
    tot = both[0]+both[1]
    assert both[0,0,0] == F(436, 1000) and tot[0,0] == 1
    assert not np.any(tot[1:first, 0]) and not np.any(tot[1:first, first:])
    return both
