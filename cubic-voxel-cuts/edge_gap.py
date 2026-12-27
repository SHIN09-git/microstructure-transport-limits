"""Bound the first insulating correction on both conducting iso10 complements.

The linear systems are untrusted trial generators. The decisions use integer
face, divergence, moment and network identities with final rational bounds.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, isqrt, lcm

import numpy as np

from check10 import material, scalar_symmetry
from hpcheck import D, check_lower, check_upper, reconcile, repair
from hpower import samples, scalar, trial, vector


def root(q):
    """Outward rational square root."""
    q = F(q)
    assert q >= 0
    scale = 10**12
    return F(isqrt((q.numerator * scale**2) // q.denominator) + 1, scale)


def pi_box():
    def atan(n):
        # A negative final term gives a lower bound.
        lo = sum(F((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(110))
        return lo, lo + F(1, 221 * n**221)

    a, b = atan(5)
    c, d = atan(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def geometry(h):
    """List internal contacts once and orient all conducting faces."""
    assert h.shape == (10, 10, 10)
    pos = np.argwhere(h)
    idx = np.full(h.shape, -1)
    idx[h] = np.arange(len(pos))

    def code(p):
        return int(idx[tuple(p % 10)])

    axes = np.eye(3, dtype=int)
    faces, contacts = [], []
    for i, p in enumerate(pos):
        for a in axes:
            j = code(p + a)
            if j >= 0:
                faces.append((i, j))
        for a, b in combinations(axes, 2):
            for sign in (1, -1):
                d = a + sign * b
                j = code(p + d)
                if j >= 0 and code(p + a) < 0 and code(p + sign * b) < 0:
                    contacts.append((i, j, tuple(map(int, d))))

    active = {u for f in faces for u in f}
    small = set(range(len(pos))) - active
    assert len(small) == 4
    cross = [(i, j, d) for i, j, d in contacts if i in small or j in small]
    assert len(cross) == 6 and all(i in small and j in small for i, j, d in cross)
    # The six isolated-to-isolated jumps vanish in a common local lift.
    offsets = {min(small): 0}
    for _ in small:
        for i, j, d in cross:
            if i in offsets:
                offsets[j] = offsets[i] - d[0]
            if j in offsets:
                offsets[i] = offsets[j] + d[0]
    assert set(offsets) == small
    assert all(offsets[j] - offsets[i] == -d[0] for i, j, d in cross)
    edges = [e for e in contacts if e[0] in active]
    assert len(edges) == 54 and len(contacts) == 60
    return faces, edges


def powers(p):
    # Shifted integrated Legendre coefficients, in ascending powers.
    T = np.zeros((p + 1, p + 1), dtype=object)
    T[0, 0], T[0, 1], T[1, 1] = 1, -1, 1
    for n in range(1, p):
        for j in range(n + 1):
            v = (-1) ** (n - j) * comb(n, j) * comb(n + j, j)
            assert v % (j + 1) == 0
            T[n + 1, j + 1] = v // (j + 1)
    return T


def kernel(p):
    # Monomial moments times a common integer denominator. An extra 1/pi
    # is needed exactly when both transverse exponents are odd.
    den = factorial(3 * p + 3) * 4 ** (3 * p + 6)

    def gamma_twice(n):
        # Gamma(n/2), stripping one factor sqrt(pi) for half-integers.
        if not n % 2:
            return F(factorial(n // 2 - 1))
        m = n // 2
        return F(factorial(2 * m), 4**m * factorial(m))

    moments = []
    for i, j, k in np.ndindex((p + 1,) * 3):
        n = i + j + k
        t = 6 * den // factorial(n + 3)
        t *= gamma_twice(i + 1) * gamma_twice(j + 1) * gamma_twice(i + j + 2 * k + 4)
        assert t.denominator == 1
        moments.append((n, i % 2 * (j % 2), int(t)))
    return den, moments


def orient(cell, d, top):
    """Transverse axes first, with origin at the appropriate edge end."""
    ids = [i for i in range(3) if d[i]] + [d.index(0)]
    z = cell.transpose(ids)
    for k, reverse in enumerate((d[ids[0]] > 0, d[ids[1]] > 0, top)):
        if reverse:
            z = np.swapaxes(z, 0, k).copy()
            z[[0, 1]] = z[[1, 0]]
            z[3::2] *= -1
            z = np.swapaxes(z, 0, k)
    return z


def half_polynomial(data, T, moments):
    # Integer tensor conversion, no evaluation in the power basis with floats.
    x = data.astype(object)
    assert type(x.flat[0]) is int
    for _ in range(3):
        x = np.moveaxis(x @ T, -1, 0)
    out = [[0] * (3 * len(T) - 2) for _ in range(2)]
    for v, (n, b, weight) in zip(x.ravel(), moments):
        out[b][n] += int(v) * weight
    return out


def profile(u, edges):
    """Enclose each half on t in [0,1] by a rational polynomial +/- 1e-12."""
    p = u.shape[1] - 1
    T = powers(p)
    den, moments = kernel(p)
    pi_lo, pi_hi = pi_box()
    scale = 10**105
    ip = int(scale / pi_hi)
    assert F(ip, scale) <= 1 / pi_hi < 1 / pi_lo <= F(ip + 1, scale)
    full = den * D * scale
    rows = []
    for i, j, d in edges:
        halves = []
        for top in (False, True):
            data = orient(u[j], tuple(-a for a in d), top) - orient(u[i], d, top)
            data[:2, :2, :2] += d[0] * D
            a, b = half_polynomial(data, T, moments)
            assert sum(map(abs, b)) * 10**12 < full
            halves.append([x * scale + y * ip for x, y in zip(a, b)])
        rows.append(halves)
    return rows, full


def moments_of_profile(rows, full):
    """Constant reference q, 2<q,profile>-|q|^2 and fluctuation bound."""
    deg = len(rows[0][0]) - 1
    den = lcm(*range(1, 2 * deg + 2))
    w = [den // (k + 1) for k in range(2 * deg + 1)]
    size = 10**6
    q, residual, linear = [], 0, F(0)
    for halves in rows:
        avg = F(sum(v * w[k] for h in halves for k, v in enumerate(h)), 2 * den * full)
        a = round(avg * size)
        q.append(a)
        linear += (2 * avg - F(a, size)) * F(a, size)
        for h in halves:
            coef = [v * size for v in h]
            coef[0] -= a * full
            residual += sum(
                x * sum(y * w[i + j] for j, y in enumerate(coef))
                for i, x in enumerate(coef)
            )
    err = 2 * sum(map(abs, q)) * F(1, size * 10**12)
    rad = root(F(residual, 2 * den * (full * size) ** 2)) + root(len(rows)) / 10**12
    return q, size, linear, err, rad


def network(n, faces, edges, q, size):
    """Exact integer flows for every mean jump; float solve only selects flows."""
    m = len(edges)
    adj = [[] for _ in range(n)]
    for k, (a, b) in enumerate(faces):
        adj[a].append((b, k, 1))
        adj[b].append((a, k, -1))
    active = [i for i in range(n) if adj[i]]
    root_node = active[0]
    order = [(root_node, None, None, None)]
    seen = {root_node}
    for i, *_ in order:
        for j, k, sign in adj[i]:
            if j not in seen:
                seen.add(j)
                order.append((j, i, k, sign))
    assert len(seen) == len(active) == 560
    B = np.zeros((n, m), np.int64)
    for k, (a, b, _) in enumerate(edges):
        assert a in seen and b in seen and a != b
        B[a, k], B[b, k] = -1, 1
    assert max(np.abs(B).sum(1)) <= 3
    start, end = np.array(faces).T
    unit = 2**20
    lap = np.diag([len(row) for row in adj])
    lap[start, end] -= 1
    lap[end, start] -= 1
    reduced = active[1:]
    w = np.zeros_like(B, dtype=float)
    w[reduced] = np.linalg.solve(lap[np.ix_(reduced, reduced)], B[reduced])
    assert np.max(np.abs(w)) < n
    f = np.rint(unit * (w[end] - w[start])).astype(np.int64)

    def residual():
        g = B * unit
        np.add.at(g, start, f)
        np.add.at(g, end, -f)
        return g

    gap = residual()
    for j, i, k, sign in order[:0:-1]:
        f[k] += sign * gap[j]
        gap[i] += gap[j]
    assert int(np.max(np.abs(f))) <= 2 * unit and not residual().any()
    assert len(f) * (2 * unit) ** 2 < 2**62
    gram = f.T @ f
    lam = max(sum(abs(int(v)) for v in row) for row in gram)
    g2 = sum(
        int(v) * q[i] * q[j] for i, row in enumerate(gram) for j, v in enumerate(row)
    )
    b2 = sum(sum(int(abs(v)) * abs(q[j]) for j, v in enumerate(row)) ** 2 for row in B)
    return F(lam, unit**2), root(F(g2, (size * unit) ** 2)), root(F(b2, size**2))


def coefficient(h, u, lo):
    hi = check_upper(h, u)
    E = (hi - lo) * h.size
    faces, edges = geometry(h)
    rows, full = profile(u, edges)
    q, size, linear, err, rad = moments_of_profile(rows, full)
    lam, graph, cell = network(len(u), faces, edges, q, size)
    a, b = F(195, 100), F(3128, 1000)
    H = graph + a * cell
    T = root((root(lam) + a * root(6)) ** 2 + 6 * b**2)
    low = (linear - err - 2 * H * root(E)) / h.size
    high = (linear + err + 2 * H * root(E) + (rad + T * root(E)) ** 2) / h.size
    for title, values in (
        ("K(0), E", (lo, hi, E)),
        ("linear, rad", (linear, rad)),
        ("lambda, graph, cell, H, T", (lam, graph, cell, H, T)),
        ("C", (low, high)),
    ):
        print(title, *(round(float(x), 10) for x in values), flush=True)
    return low, high


def sanity():
    a, b = pi_box()
    assert F("3.14159") < a < b < F("3.14160")
    assert root(24 / a - 1) / a + 2 * root(1 / a) < F(195, 100)
    assert 2 * root(F(192, 25) / a) < F(3128, 1000)
    den, mom = kernel(3)

    def value(i, j, k):
        n, odd, x = mom[(i * 4 + j) * 4 + k]
        assert n == i + j + k
        return odd, F(x, den)

    assert value(0, 0, 0) == (0, 1)
    assert value(1, 0, 0) == (0, F(3, 16))
    assert value(0, 0, 1) == (0, F(1, 2))
    assert value(1, 1, 0) == (1, F(1, 10))
    assert value(2, 0, 0) == (0, F(1, 20))
    assert value(0, 0, 2) == (0, F(3, 10))
    T = powers(3)
    # Axis reversal and the axial-coordinate moment.
    test = np.arange(64).reshape(4, 4, 4)
    for d in [(1, 1, 0), (-1, 1, 0)]:
        assert np.array_equal(orient(orient(test, d, True), d, True), test)
    x = np.zeros_like(test)
    x[:2, :2, 1] = 2
    aa, bb = half_polynomial(x, T, mom)
    assert aa == [0, den] + [0] * 8 and not any(bb)
    # For the harmonic reflected test 2 z^2 - x^2 - y^2, the averaged
    # value equals twice the squared axial coordinate of the centre.
    x.fill(0)
    for axis, weight in enumerate((-1, -1, 2)):
        y = np.moveaxis(x, axis, 0)
        y[1:3, :2, :2] += weight
    aa, bb = half_polynomial(x, T, mom)
    assert aa == [0, 0, den // 2] + [0] * 7 and not any(bb)
    # Deliberate violations of the two independent energy checks.
    strip = np.zeros((3, 3, 3), bool)
    strip[0:2, 0, 0] = True
    bad = np.zeros((2, 3, 3, 3), np.int64)
    bad[0, 1, :2, :2] = D
    assert check_upper(strip, bad) > 0
    bad[0, 1, 0, 0] += 1
    flux = np.zeros((2, 3, 3, 2, 2), np.int64)
    flux[0, 0, 2, 1, 0] = 1
    for fn, field in ((check_upper, bad), (check_lower, flux)):
        try:
            fn(strip, field)
        except AssertionError:
            continue
        raise AssertionError("bad field was accepted")


def run(p=20):
    sanity()
    masks = list(samples())
    for h, source in zip(masks, material("iso10"), strict=True):
        scalar_symmetry(source)
        assert set(zip(*np.where(~h))) == source and int(h.sum()) == 564
    kit = vector(p)
    lower = [
        check_lower(h, repair(h, trial(h, p, True, kit, verbose=False))) for h in masks
    ]
    del kit
    kit = scalar(p)
    bounds = []
    for h, lo in zip(masks, lower):
        u = reconcile(h, trial(h, p, False, kit, verbose=False))
        cutoffs = [(F("0.358978"), F("0.359047")), (F("0.359260"), F("0.359322"))]
        left, right = cutoffs[len(bounds)]
        assert left < lo <= check_upper(h, u) < right
        bounds.append(coefficient(h, u, lo))
    (la, ua), (lb, ub) = bounds
    assert F("0.0966") < la < ua < F("0.1725")
    assert F("0.1934") < lb < ub < F("0.3149")
    assert lb - ua > F("0.0209")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    run()
