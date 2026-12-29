"""Rational reference-cell integrals for alternating-edge enrichments.

All polynomial coefficients use increasing powers.  A transverse variable X
is twice the inward distance, so the square of support is [0,1]^2.
"""

from fractions import Fraction as F
from math import comb, lcm

import numpy as np


def integerize(matrix):
    """Clear denominators before a matrix product. No fixed-width products."""
    matrix = np.asarray(matrix, dtype=object)
    vals = [F(x) for x in matrix.flat]
    scale = lcm(*(x.denominator for x in vals))
    arr = np.array([x.numerator * (scale // x.denominator) for x in vals], dtype=object)
    return arr.reshape(matrix.shape), scale


def product(*matrices):
    a, d = integerize(matrices[0])
    for x in matrices[1:]:
        b, k = integerize(x)
        a = a @ b
        d *= k
    return a * F(1, d)


def basis(p, dual):
    """Legendre coefficients of F, its derivative, Q and its derivative."""
    L = np.zeros((p + 1, p + 1), object)
    D = np.zeros_like(L)
    L[:2, :2] = [[F(1, 2), F(1, 2)], [-F(1, 2), F(1, 2)]]
    D[0, 0] = -1
    for i in range(1, p + 1):
        D[i - 1, i] = 1
        if i >= 2:
            L[i, i] = F(1, 2 * (2 * i - 1))
            L[i - 2, i] = -L[i, i]
    if dual:
        Q = np.eye(p + 1, dtype=object)[:, :p]
        return L, D, Q, np.zeros_like(Q)
    return L, D, L[:, 2:], D[:, 2:]


def half_legendre(p):
    """Column i is P_i(X/2) for the shifted Legendre polynomial."""
    a = np.zeros((p + 1, p + 1), object)
    for i in range(p + 1):
        for j in range(i + 1):
            a[j, i] = F((-1) ** (i - j) * comb(i, j) * comb(i + j, j), 2**j)
    return a


def sector(alpha, turn, cut=4):
    """W and its two physical derivatives on X>=Y, after dividing by r^(alpha-1)."""
    assert isinstance(alpha, F) and 0 < alpha < 1 and cut >= 1
    if turn:
        angular = {0: 1, 1: F(-127, 100), 3: F(39, 100), 5: F(-12, 100)}
        assert sum(angular.values()) == 0
    else:
        angular = {0: 1, 2: alpha / 2, 4: -alpha / 5, 6: alpha / 20}
    data = np.zeros((3, 4 * cut + 2, 2 * cut + 7), object)
    for i in range(cut + 1):
        for j in range(cut + 1):
            b = (-1) ** (i + j) * comb(cut, i) * comb(cut, j)
            for h, g in angular.items():
                n, k = 2 * (i + j), 2 * j + h
                data[0, n + 1, k] += b * g
                data[1, n, k] += 2 * b * g * (alpha + n - k)
                if k:
                    data[2, n, k - 1] += 2 * b * g * k
    return data


def cauchy(n, m, start):
    return np.array(
        [[1 / (F(start) + i + j) for j in range(m)] for i in range(n)], object
    )


def squares(C, alpha):
    """Transverse moments of |W|^2 and |grad W|^2 on the square."""
    _, n, t = C.shape
    A = cauchy(n, n, 2 * alpha)
    B = cauchy(t, t, 1)
    val = [(c * product(A, c, B)).sum() * F(1, 2) for c in C]
    return val[0], val[1] + val[2]


def moments(C, alpha, parity, V):
    """Moments against the full-cell shifted Legendre modes, both triangles."""
    _, n, t = C.shape
    l = len(V)
    A = cauchy(2 * l - 1, n, 1 + alpha)
    B = cauchy(t, l, 1)
    i, j = np.indices((l, l))

    def mono(c):
        return product(A, c, B)[i + j, j]

    f, x, y = map(mono, C)
    W = product(V.T, f + parity * f.T, V) * F(1, 4)
    X = product(V.T, x + parity * y.T, V) * F(1, 4)
    Y = parity * X.T
    return W, X, Y


def marginal(C, alpha, parity, p):
    """Integrate X^i times the three fields in X, holding Y fixed.

    Rows are Y^k, then Y^(alpha+n+i). On X<Y the two derivatives swap.
    On X>Y the denominator alpha+n+i-k never vanishes.
    """
    _, n, t = C.shape
    coef, scale = integerize(C)
    v = [1 / (alpha + u) for u in range(1 - t, n + p)]
    w = [F(1, u) for u in range(1, t + p + 1)]
    weights, den = integerize(v + w)
    base = len(v)
    out = np.zeros((3, t + n + p, p + 1), object)
    for i in range(p + 1):
        for j in range(n):
            for k in range(t):
                s = weights[t - 1 + j + i - k]
                r = parity * weights[base + k + i]
                for h, g in ((0, 0), (1, 2), (2, 1)):
                    plus = coef[h, j, k] * s
                    out[h, k, i] += plus
                    out[h, t + j + i, i] += coef[g, j, k] * r - plus
    return out * F(1, scale * den)


def crossing(C, alpha, parity, V, Q, Qd, dual):
    """Two perpendicular edges, both at the lower corner, axes z then x."""
    _, n, t = C.shape
    p = len(V) - 1
    W, X, Y = marginal(C, alpha, parity, p)
    powers = list(range(t)) + [alpha + i for i in range(n + p)]
    A = np.array([[1 / (1 + F(i) + j) for j in powers] for i in powers], object)
    if dual:
        R = product(X, V, Q)
        return -F(parity, 8) * product(R.T, A, R)
    R = product(W, V, Q)
    S = product(X, V, Qd)
    T = product(Y, V, Q)
    H = product(R.T, A, S)
    return F(parity, 8) * (H + H.T + product(T.T, A, T))


def tables(p, dual, alpha, turn, cut=4):
    """Matrices for energy, perpendicular overlap and mixed polynomial terms."""
    L, D, Q, Qd = basis(p, dual)
    V = half_legendre(p)
    H = np.diag([F(1, 2 * i + 1) for i in range(p + 1)])
    parity = -1 if turn else 1
    C = sector(alpha, turn, cut)
    w, g = squares(C, alpha)
    same = g * product(Q.T, H, Q) + w * product(Qd.T, H, Qd)
    pair = crossing(C, alpha, parity, V, Q, Qd, dual)
    W, X, Y = moments(C, alpha, parity, V)
    if dual:
        # x-normal and y-normal fluxes have different cyclic storage orders.
        xy = product(L.T, Y[:, :p])
        yx = -product(X[:p, :], L)
        ax = product(H[:p, :], Q)
        mixed = ((xy, ax), (yx, ax))
    else:
        tran = product(D.T, X, L) + product(L.T, Y, D)
        along = product(L.T, W, L)
        mixed = ((tran, product(L.T, H, Q)), (along, product(D.T, H, Qd)))
    return same, pair, mixed
