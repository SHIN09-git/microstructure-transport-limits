"""Search for conforming and equilibrated high-order trials on the 10^3 cell."""

from time import perf_counter
import numpy as np
from scipy import linalg as la
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components


def polynomials(p):
    # Integrated shifted Legendre modes. Columns 0,1 interpolate the endpoints.
    L = np.zeros((p + 1, p + 1))
    L[:2, :2] = [[0.5, 0.5], [-0.5, 0.5]]
    for i in range(2, p + 1):
        L[i, i] = 0.5 / (2 * i - 1)
        L[i - 2, i] = -L[i, i]
    D = np.zeros((p, p + 1))
    D[:, 1:] = np.eye(p)
    D[0, 0] = -1
    q = 2 * np.arange(p + 1) + 1.0
    mass = L.T @ (L / q[:, None])
    stiff = D.T @ (D / q[:-1, None])
    return mass, stiff, D


def kron3(K, M):
    x = np.kron(K, np.kron(M, M))
    x += np.kron(M, np.kron(K, M))
    x += np.kron(np.kron(M, M), K)
    return x


def scalar(p):
    m, k, _ = polynomials(p)
    L = kron3(k, m)
    on = np.min(np.indices((p + 1,) * 3), axis=0).ravel() < 2
    boundary = np.where(on)[0]
    inside = np.where(~on)[0]
    edge = L[np.ix_(boundary, boundary)]
    coupling = L[np.ix_(inside, boundary)]
    inner = L[np.ix_(inside, inside)]
    del L
    response = la.solve(
        inner, coupling, assume_a="pos", overwrite_a=True, check_finite=False
    )
    S = edge - coupling.T @ response
    q = np.array(np.unravel_index(boundary, (p + 1,) * 3))
    # Scale the Neumann-Neumann preconditioner in a nodal trace basis.
    from scipy.special import roots_jacobi

    knots = np.r_[-1, 1, roots_jacobi(p - 1, 1, 1)[0]]
    from numpy.polynomial.legendre import legvander

    V = legvander(knots, p)
    W = V.copy()
    W[:, 0] = (1 - knots) / 2
    W[:, 1] = (1 + knots) / 2
    for j in range(2, p + 1):
        W[:, j] = (V[:, j] - V[:, j - 2]) / (2 * (2 * j - 1))
    W = la.inv(W)
    W[0, :] = W[1, :] = 0.0
    W[0, 0] = W[1, 1] = 1.0
    T = np.ones_like(S)
    for u in q:
        T *= W[u[:, None], u[None, :]]
    S = T.T @ S @ T
    constant = np.ones(len(boundary))
    affine = knots[q[0]] / 2

    def reconstruct(t):
        t = t @ T.T
        w = np.zeros((len(t), (p + 1) ** 3))
        w[:, boundary] = t
        w[:, inside] = -(t @ response.T)
        return w.reshape(-1, p + 1, p + 1, p + 1)

    return S, constant, affine, reconstruct


def vector(p):
    mass, _, D = polynomials(p)
    inv = la.inv(mass)
    q = 2 * np.arange(p) + 1.0
    L = kron3(D @ inv @ D.T, np.diag(q))
    size = 6 * p * p
    H = np.zeros((p**3, size))
    edge = np.zeros((size, size))
    normal = np.array([-1.0, 1.0])
    R = inv[:, :2] * normal[None, :]
    base = np.kron(D @ R, np.eye(p * p))
    gram = np.kron(normal[:, None] * R[:2], np.diag(1 / np.outer(q, q).ravel()))
    order = np.arange(p**3).reshape(p, p, p)
    for k in range(3):
        block = slice(2 * k * p * p, 2 * (k + 1) * p * p)
        rows = order.transpose(k, (k + 1) % 3, (k + 2) % 3).ravel()
        H[rows, block] = base
        edge[block, block] = gram
    response = la.solve(L, H, assume_a="pos", overwrite_a=True, check_finite=False)
    S = edge - H.T @ response
    constant = np.zeros(size)
    constant[:: p * p] = 1.0
    rhs = np.zeros(size)
    rhs[0], rhs[p * p] = -1.0, 1.0

    def reconstruct(t):
        z = (t @ response.T).reshape(-1, p, p, p)
        result = np.empty((len(t), 3, p + 1, p, p))
        for k in range(3):
            zz = z.transpose(0, k + 1, (k + 1) % 3 + 1, (k + 2) % 3 + 1)
            zz = zz.reshape(len(t), p, p * p) * np.outer(q, q).ravel()
            tt = t[:, 2 * k * p * p : 2 * (k + 1) * p * p].reshape(-1, 2, p * p)
            a = R @ tt - (inv @ D.T) @ zz
            result[:, k] = a.reshape(-1, p + 1, p, p)
        result[:, 0, :2, 0, 0] += 1.0
        return result

    return S, constant, rhs, reconstruct


def mapping(h, p, dual):
    cells = np.flatnonzero(h)
    n = len(cells)
    if dual:
        idx = np.arange(h.size).reshape(h.shape)
        faces = np.stack(
            [3 * np.roll(idx, i, axis=k)[h] + k for k in range(3) for i in (1, 0)],
            axis=1,
        )
        unique, labels = np.unique(faces, return_inverse=True)
        return (labels.reshape(n, 6, 1) * p**2 + np.arange(p * p)).reshape(n, -1)
    site = np.zeros(h.shape, np.int32)
    site[h] = np.arange(n)
    on = np.min(np.indices((p + 1,) * 3), axis=0) < 2
    count = int(on.sum())
    lookup = np.full(on.shape, -1, dtype=np.int32)
    lookup[on] = np.arange(count)
    a, b = [], []
    for k in range(3):
        mask = h & np.roll(h, -1, k)
        left = site[mask, None] * count + np.take(lookup, 1, axis=k).ravel()
        right = (
            np.roll(site, -1, k)[mask, None] * count
            + np.take(lookup, 0, axis=k).ravel()
        )
        a.append(left.ravel())
        b.append(right.ravel())
    rows, cols = np.concatenate(a), np.concatenate(b)
    matrix = coo_matrix(
        (np.ones(len(rows), np.int8), (rows, cols)), shape=(n * count, n * count)
    )
    return connected_components(matrix, directed=False)[1].reshape(n, count)


def trial(h, p, dual, kit=None, tol=1e-8, verbose=True, conductivity=None):
    t0 = perf_counter()
    S, constant, drive, reconstruct = kit if kit else (vector if dual else scalar)(p)
    S = (S + S.T) / 2
    ix = mapping(h, p, dual)
    if verbose:
        print(
            "size",
            ix.max() + 1,
            ix.shape,
            "setup",
            round(perf_counter() - t0, 2),
            flush=True,
        )
    weight = np.ones((len(ix), 1)) if conductivity is None else conductivity[h, None]

    def merge(a):
        return np.bincount(ix.ravel(), a.ravel())

    factor = 1 / merge(np.broadcast_to(weight, ix.shape))
    pin = S + np.outer(constant, constant) / np.dot(constant, constant) ** 2
    inv = la.inv(pin)

    def pre(r):
        return factor * merge(((factor * r)[ix] @ inv.T) * weight)

    if dual:
        vec = drive
    else:
        vec = S @ drive
    b = -merge(vec[None, :] * weight)
    x = np.zeros_like(b)
    r = b.copy()
    d = pre(r)
    v = v0 = d @ r
    for it in range(600):
        a = merge((d[ix] @ S.T) * weight)
        alpha = v / (d @ a)
        x += alpha * d
        r -= alpha * a
        z = pre(r)
        nv = r @ z
        if nv < v0 * tol**2:
            break
        d = z + (nv / v) * d
        v = nv
    if dual:
        val = (weight.sum() - b @ x) / h.size
        t = x[ix]
    else:
        val = (weight.sum() * (drive @ S @ drive) - b @ x) / h.size
        t = x[ix] + drive
    if verbose:
        print(
            "order",
            p,
            "dual",
            dual,
            "energy",
            val,
            "steps",
            it + 1,
            "res",
            np.sqrt(nv / v0),
            "time",
            round(perf_counter() - t0, 2),
            flush=True,
        )
    out = reconstruct(t)
    if dual and conductivity is not None:
        out *= weight.reshape(-1, 1, 1, 1, 1)
    return out


def samples():
    from check10 import material

    for high in material("iso10"):
        h = np.ones((10, 10, 10), bool)
        h[tuple(zip(*high))] = False
        yield h
