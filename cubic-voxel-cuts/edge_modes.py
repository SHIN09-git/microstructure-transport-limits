"""Search for additive edge modes and compatible polynomial trials.

Only edge_bounds.py and edge_integrals.py evaluate the certified extra
energies. This search uses a different, floating point quadrature.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_jacobi

from hpower import polynomials


def quad(n, b=0):
    x, w = roots_jacobi(n, 0, b)
    return (1 + x) / 2, w / 2 ** (1 + b)


def modes(x, p):
    return legvander(2 * x - 1, p)


def op(p):
    """Integrated to ordinary shifted Legendre coefficients."""
    L = np.eye(p + 1)
    L[:2, :2] = [[0.5, 0.5], [-0.5, 0.5]]
    for i in range(2, p + 1):
        L[i, i] = 0.5 / (2 * i - 1)
        L[i - 2, i] = -L[i, i]
    return L


def axial(p, dual):
    """Scalar amplitudes vanish at the two ends. Curl amplitudes need not."""
    if dual:
        return np.eye(p), np.zeros((p, p))
    return op(p)[:, 2:], np.vstack((polynomials(p)[2][:, 2:], np.zeros((1, p - 1))))


def shape(x, y, a, q):
    """W, W_x, W_y, divided by r**(a-1), x,y twice local distance."""
    r = np.maximum(x, y)
    t = np.minimum(x, y) / r
    if q:
        g = 1 - 1.27 * t + 0.39 * t**3 - 0.12 * t**5
        gp = -1.27 + 1.17 * t**2 - 0.6 * t**4
    else:
        g = 1 + a * (0.5 * t**2 - 0.2 * t**4 + 0.05 * t**6)
        gp = a * (t - 0.8 * t**3 + 0.3 * t**5)
    d0 = a * g - t * gp
    u, v = np.where(x >= y, d0, gp), np.where(x >= y, gp, d0)
    f = (1 - x * x) * (1 - y * y)
    fx = -2 * x * (1 - y * y)
    fy = -2 * y * (1 - x * x)
    h = np.where(x >= y, 1.0, -1.0) if q else 1.0
    return (
        h * r * g * f**4,
        2 * h * f**3 * (u * f + 4 * r * g * fx),
        2 * h * f**3 * (v * f + 4 * r * g * fy),
    )


def m2(p, dual, a, q):
    """Transverse Legendre moments against the value and two derivatives."""
    n = p + 14
    r, wr = quad(n, a)
    t, wt = quad(n)
    r = r[:, None]
    t = t[None, :]
    x = r + 0 * t
    y = r * t
    U = modes(x.ravel() / 2, p)
    V = modes(y.ravel() / 2, p)
    w = np.outer(wr, wt) / 4
    A, B, C = [U.T @ ((w * f).reshape(-1, 1) * V) for f in shape(x, y, a, q)]
    k = 1 - 2 * q
    V = A + k * A.T
    X = B + k * C.T
    Y = C + k * B.T
    L, D = axial(p, dual)
    D = D / (2 * np.arange(len(D))[:, None] + 1)
    L = L / (2 * np.arange(len(L))[:, None] + 1)
    if dual:
        L = np.pad(L, ((0, 1), (0, 0)))
        D = np.pad(D, ((0, 1), (0, 0)))

    def times(x, y):
        return x[:, :, None, None] * y[None, None, :, :]

    if dual:
        return np.array([times(Y, L), -times(X, L), times(V, D)])
    return np.array([times(X, L), times(Y, L), times(V, D)])


def gram(p, dual, a, q):
    r, wr = quad(20, 2 * a - 1)
    t, wt = quad(20)
    V, X, Y = shape(r[:, None], r[:, None] * t[None, :], a, q)
    L, D = axial(p, dual)
    w = 1 / (2 * np.arange(len(L)) + 1)
    B = (L.T * w) @ L
    C = (D.T * w) @ D
    return (wr @ (X * X + Y * Y) @ wt) * B / 2 + (wr @ (V * V) @ wt) * C / 2


def pair_gram(p, dual, a, q):
    # First edge along z, next along x. Both have their anchor at (0,0,0).
    n = p + 23
    b, bw = quad(n, 2 * a)
    d, dw = quad(n)
    L, D = axial(p, dual)
    result = np.zeros((L.shape[1],) * 2)
    for i, j, k in permutations(range(3)):
        g, gw = quad(n, 1.0 if i == 1 else a)
        coords = [None] * 3
        A, B, C = np.meshgrid(b, g, d, indexing="ij")
        coords[i] = A.ravel()
        coords[j] = (A * B).ravel()
        coords[k] = (A * B * C).ravel()
        x, y, z = coords
        w = (bw[:, None, None] * gw[None, :, None] * dw[None, None, :]).ravel() / 8
        v, u1, u2 = shape(x, y, a, q)
        u, v1, v2 = shape(y, z, a, q)
        X = modes(x / 2, len(L) - 1)
        Z = modes(z / 2, len(L) - 1)

        def term(l, r, m, Z=Z, w=w, X=X):
            return l.T @ (Z.T @ ((m * w)[:, None] * X)) @ r

        if dual:
            result -= term(L, L, u1 * v2)
        else:
            result += term(L, D, u1 * u) + term(L, L, u2 * v1) + term(D, L, v * v2)
    return result


def topology(h):
    """All four incident octants and orientation of each alternating edge."""
    out = defaultdict(list)
    N = 0
    for k in range(3):
        x, y = (k + 1) % 3, (k + 2) % 3
        refs = [np.roll(np.roll(h, i, x), j, y) for i, j in product(range(2), repeat=2)]
        a, b, c, d = refs
        for pt in zip(*np.where((a == d) & (a != b) & (b == c))):
            for i, j in product(range(2), repeat=2):
                v = list(pt)
                v[x] = (v[x] - i) % h.shape[x]
                v[y] = (v[y] - j) % h.shape[y]
                out[np.ravel_multi_index(tuple(v), h.shape)].append(
                    (N, k, 1 - 2 * i, 1 - 2 * j)
                )
            N += 1
    return N, out


def signs(k, s, t):
    w = [1] * 3
    w[(k + 1) % 3] = s
    w[(k + 2) % 3] = t
    return w


def edge_cross(pair, dual, x, y):
    # Columns at first edge; rows at second after transpose if necessary.
    _, k, s, t = x
    _, l, u, v = y
    if l == k:
        return np.zeros_like(pair)
    if (l - k) % 3 == 2:
        return edge_cross(pair, dual, y, x).T
    if t != u:
        return np.zeros_like(pair)
    parity = (-1) ** np.arange(len(pair))
    return (
        pair
        * (parity[:, None] if v < 0 else 1)
        * (parity[None, :] if s < 0 else 1)
        * (t * v if dual else s * u)
    )


def map_axis(a, t, k):
    return np.moveaxis(np.moveaxis(a, k, -1) @ t.T, -1, k)


def transform(a, *ops):
    for k, t in enumerate(ops):
        a = map_axis(a, t, k)
    return a


def orient(leg, dual, id):
    _, k, s, t = id
    n = leg.shape[1]
    parity = (-1.0) ** np.arange(n)
    a = leg
    if s < 0:
        a = a * parity[None, :, None, None, None]
    if t < 0:
        a = a * parity[None, None, :, None, None]
    axes = np.roll(np.arange(3), k + 1)
    a = a[axes].transpose(0, *(axes + 1), 4)
    return a * (t if dual else s) * np.array(signs(k, s, t))[:, None, None, None, None]


def edge_load(leg, dual, p):
    L = op(p)
    if dual:
        B = []
        for i in range(3):
            w = leg[i].transpose(i, (i + 1) % 3, (i + 2) % 3, 3)
            B.append(map_axis(w[:, :p, :p], L.T, 0))
        return np.array(B)
    D = polynomials(p)[2]
    out = 0.0
    for i in range(3):
        t = [L.T] * 3
        t[i] = D.T
        w = leg[i].take(np.arange(p), axis=i)
        out += transform(w, *t)
    return out


def fast_solve(A, B):
    """Invert a three-axis Kronecker sum by simultaneous diagonalization."""
    from scipy.linalg import eigh

    d, U = eigh(A, B)
    scale = 1 / (d[:, None, None] + d[None, :, None] + d[None, None, :])

    def solve(f):
        z = transform(f, U.T, U.T, U.T)
        return transform(z * scale[:, :, :, None], U, U, U)

    return solve


def projection(p, dual):
    """Condense into scalar boundary nodes or flux face multipliers.

    Scalar case: remove the projection onto interior bubbles. In the flux
    case project the load onto the local divergence-free polynomial space
    and return the outward normal moments of that projection.
    """
    M, K, D = polynomials(p)
    if not dual:
        solve = fast_solve(K[2:, 2:], M[2:, 2:])
        on = np.min(np.indices((p + 1,) * 3), axis=0) < 2
        knots = np.r_[-1, 1, roots_jacobi(p - 1, 1, 1)[0]]
        W = np.linalg.inv(legvander(knots, p) @ op(p))
        W[:2, :] = 0.0
        W[0, 0] = W[1, 1] = 1.0

        def condense(f):
            z = np.zeros_like(f)
            z[2:, 2:, 2:] = solve(f[2:, 2:, 2:])
            r = f.copy()
            for k in range(3):
                t = [M] * 3
                t[k] = K
                r -= transform(z, *t)
            return z, transform(r, W.T, W.T, W.T)[on, :]

        return condense
    inv = np.linalg.inv(M)
    q = 2 * np.arange(p) + 1.0
    weight = q[None, :, None, None] * q[None, None, :, None]
    solve = fast_solve(D @ inv @ D.T, np.diag(q))

    def condense(f):
        a = np.array([map_axis(m, inv, 0) * weight for m in f])
        div = sum(
            map_axis(a[k], D, 0).transpose((-k) % 3, (1 - k) % 3, (2 - k) % 3, 3)
            for k in range(3)
        )
        z = solve(div)
        for k in range(3):
            zz = z.transpose(k, (k + 1) % 3, (k + 2) % 3, 3)
            a[k] -= map_axis(zz, inv @ D.T, 0) * weight
        norm = a[:, :2] * np.array([-1, 1])[None, :, None, None, None]
        norm = norm / weight[None]
        return a, norm.reshape(6 * p * p, -1)

    return condense


def cache(p, dual):
    from hpower import mapping, scalar, vector

    h = np.ones((10,) * 3, bool)
    S, constant, drive, reconstruct = (vector if dual else scalar)(p)
    S = (S + S.T) / 2
    pin = S + np.outer(constant, constant) / (constant @ constant) ** 2
    inv = np.linalg.inv(pin)
    return S, drive, reconstruct, mapping(h, p, dual), inv


def assemble(h, p, dual, a, c, kit):
    """Form the residual Gram matrix R of the local projections.

    C couples the new amplitudes to the trace solve at the affected sites.
    A fixed local geometry uses one of just 24 projection tables.
    """
    import scipy.sparse as sp
    from scipy.linalg import cho_factor, cho_solve

    _, drive, rec, ix, _ = kit
    w = np.where(h.ravel(), 1.0, 1.0 / c)
    N, topo = topology(h)
    m = p if dual else p - 1
    R = np.zeros((N * m,) * 2)
    shift = np.zeros(N * m)
    bb = []
    rr = []
    cc = []

    def sl(x):
        return slice(m * x[0], m * (x[0] + 1))

    G = [gram(p, dual, a, q) for q in [0, 1]]
    J = [pair_gram(p, dual, a, q) for q in [0, 1]]
    A = [m2(p, dual, a, q) for q in [0, 1]]
    solve = projection(p, dual)

    @lru_cache(None)
    def data(q, k, s, t):
        f = edge_load(orient(A[q], dual, (0, k, s, t)), dual, p)
        z, B = solve(f)
        return f, z, B

    @lru_cache(None)
    def block(q, u, v):
        d = data(q, *u)[0].reshape(-1, m)
        z = data(q, *v)[1].reshape(-1, m)
        a = G[q] if u == v else edge_cross(J[q], dual, (0, *u), (0, *v))
        return a - d.T @ z

    for cell, edges in topo.items():
        q = int(h.ravel()[cell]) == dual
        weight = w[cell]
        for u in edges:
            B = data(q, *u[1:])[2] * (1 if dual else weight)
            bb.append(B)
            rr.append(ix[cell])
            cc.append(m * u[0] + np.arange(m))
            if not dual:
                shift[sl(u)] += drive @ B
            for v in edges:
                R[sl(u), sl(v)] += block(q, u[1:], v[1:]) * (
                    1 / weight if dual else weight
                )
    BB = np.stack(bb)
    rows = np.broadcast_to(np.array(rr)[:, :, None], BB.shape)
    cols = np.broadcast_to(np.array(cc)[:, None, :], BB.shape)
    C = sp.coo_matrix(
        (BB.ravel(), (rows.ravel(), cols.ravel())), shape=(ix.max() + 1, N * m)
    ).tocsr()
    ids = np.flatnonzero(np.diff(C.indptr))
    C = C[ids].tocsr()
    C.eliminate_zeros()
    CT = C.T.tocsr()
    # Weights scale with contrast. This diagnostic concerns only the
    # floating search. The energy check uses exact symmetric forms.
    assert abs(R - R.T).max() < 1e-10 * max(1.0, abs(R).max())
    cf = cho_factor((R + R.T) / 2)

    def solve_r(z):
        return cho_solve(cf, z, check_finite=False)

    def reconstruct(x, z):
        y = rec(x[ix] if dual else x[ix] + drive)
        if dual:
            y *= w[:, None, None, None, None]
        for cell, edges in topo.items():
            for u in edges:
                q = int(h.ravel()[cell]) == dual
                P = data(q, *u[1:])[1]
                y[cell] -= np.tensordot(P, z[sl(u)], axes=(-1, 0))
        return y

    return ids, C, CT, solve_r, shift, reconstruct


def fit(h, p, dual, a, c, kit, tol=2e-7, verbose=True, maxit=600):
    """Eliminate edge amplitudes, then solve for the original trace variables."""
    from time import perf_counter

    start = perf_counter()
    S, drive, _, ix, inv = kit
    ids, C, CT, solve_r, shift, reconstruct = assemble(h, p, dual, a, c, kit)
    w = np.where(h.ravel(), 1.0, 1.0 / c)[:, None]

    def merge(t):
        return np.bincount(ix.ravel(), t.ravel())

    factor = 1 / merge(np.broadcast_to(w, ix.shape))

    def pre(r):
        return factor * merge(((r * factor)[ix] @ inv.T) * w)

    def mv(x):
        y = merge((x[ix] @ S.T) * w)
        # Minimizing over potentials subtracts the Schur term. Maximizing
        # over divergence-free fluxes adds it in the multiplier solve.
        y[ids] += (1 if dual else -1) * (C @ solve_r(CT @ x[ids]))
        return y

    b = -merge((drive if dual else S @ drive)[None, :] * w)
    base = w.sum() * (1 if dual else drive @ S @ drive)
    if not dual:
        b[ids] += C @ solve_r(shift)
        base -= shift @ solve_r(shift)
    t1 = perf_counter()
    r = b.copy()
    x = np.zeros_like(b)
    d = pre(r)
    v = v0 = r @ d
    for it in range(maxit):
        y = mv(d)
        alpha = v / (d @ y)
        x += alpha * d
        r -= alpha * y
        z = pre(r)
        nv = r @ z
        if nv < v0 * tol**2:
            break
        d = z + (nv / v) * d
        v = nv
    val = (base - b @ x) / h.size
    if verbose:
        print(
            "p",
            p,
            "dual",
            dual,
            "c",
            c,
            "E",
            val,
            "setup",
            round(t1 - start, 2),
            "fit",
            round(perf_counter() - t1, 2),
            "it",
            it + 1,
            "res",
            np.sqrt(nv / v0),
            flush=True,
        )
    z = -solve_r(shift + CT @ x[ids])
    return val, reconstruct(x, z), z
