"""Certify the reversed real experiment and a complex disk by rational arithmetic."""

from fractions import Fraction as F
import numpy as np
from check10 import material, observations
from topology10 import CELL, pieces
from integrate10 import gram
from fields10 import weak_fields
from weak10 import bernstein, bounds, NODES


def diagonal_sums(a):
    """Coefficients of (1,t,...) A (1,t,...)^T, no complex conjugation."""
    n = len(a)
    return np.array(
        [sum(a[i, j] for i in range(n) for j in range(n) if i + j == k) for k in range(2 * n - 1)]
    )


def polynomial(a):
    """Return bilinear center C(t), squared defect, Gram matrix of residual powers."""
    unit = np.eye(9, dtype=int).astype(object)
    e, g, s = unit[0], unit[1], unit[5]
    basis = np.array([[1, 0, 0], [-6, 8, -2], [8, -16, 8]], dtype=object)
    assert all(
        np.array_equal(np.array([F(1), t, t * t]) @ basis, unit[i, :3]) for i, t in enumerate(NODES)
    )
    h, q = basis @ unit[2:5], basis @ unit[6:9]
    eps = -e @ (a[0] - a[1]) @ g
    c = np.array([F(0)] * 7)
    rr = np.zeros((4, 4), dtype=object)
    for b, form in zip([1, -1], a):
        w = F(1, 2) * (b * e + g - s)
        eps += w @ form @ w
        z = np.vstack([w, -h])
        r = b * z
        r[:3] += q - h
        rr += r @ form @ r.T
        c += b * diagonal_sums(z @ form @ z.T)
        c[1:6] += diagonal_sums(h @ form @ h.T)
        c[:3] += 2 * ((b * e - w) @ form @ h.T + w @ form @ q.T)
    assert eps >= 0 and np.array_equal(rr, rr.T)
    return c, eps, rr


def real(a, b, r, target):
    def p(x):
        t = x * r
        return (1 - t) * (1 + t) ** 2 * (bounds(b, t)[0] - bounds(a, t)[1] - target)

    coeff = bernstein(p, 9)
    assert all(isinstance(v, F) and v > 0 for v in coeff)
    print("Reversed real, t <=", r, "min coefficient after margin", float(min(coeff)))


def disk(a, b, radius, target):
    left, right = polynomial(a), polynomial(b)
    delta = right[0] - left[0]

    def p(x):
        y = 2 * x - 1  # cos(theta)
        cheb = [F(1), y]
        for _ in range(5):
            cheb.append(2 * y * cheb[-1] - cheb[-2])
        mid = sum(c * radius**k * cheb[k] for k, c in enumerate(delta))
        for _, eps, rr in [left, right]:
            # Squared norm uses conjugation. The center above does not.
            r2 = sum(
                rr[i, j] * radius ** (i + j) * cheb[abs(i - j)] for i in range(4) for j in range(4)
            )
            assert r2 >= 0
            mid -= (3 * eps + (F(1, 2) + radius) * r2) / (1 - radius)
        return mid - target

    coeff = bernstein(p, 6)
    assert all(isinstance(v, F) and v > 0 for v in coeff)
    print(
        "Complex circle |t| =",
        radius,
        "coefficients after margin",
        *(f"{float(v):.9f}" for v in coeff),
    )
    assert p(F(1)) + target < F(1, 1000)  # More ambitious margin fails here.


def check():
    observations(*material("iso10"))
    for high in material("iso10"):
        low = pieces(set(CELL) - high, 1)
        assert [len(p) for p, _ in low] == [560, 1, 1, 1, 1]
        assert {(1, 0, 0), (0, 1, 0), (0, 0, 1)} <= low[0][1]
    m = 16
    # Reverse high and low both in the search and in the two phase integrals.
    a, b = (gram(k, m, *weak_fields(k, m, NODES, polarity=-1))[::-1] for k in [0, 1])
    real(a, b, F(1, 3), F(1, 500))
    real(a, b, F(1, 2), F(1, 10000))
    disk(a, b, F(1, 4), F(1, 2000))


if __name__ == "__main__":
    check()
