"""A continuum comparison down to t=0 via exact phase Gram matrices."""
from fractions import Fraction as F
from math import comb
import numpy as np
from integrate10 import gram
from fields10 import weak_fields
from check10 import material, observations

NODES = [F(0), F(1,4), F(1,2)]
TMAX = F(2,3)
TARGET = F(1,250)


def bounds(a, t):
    """Bounds on M(t) using G0 = (b e + g - s)/2 and a quadratic pair h,q."""
    unit = np.eye(9, dtype=int).astype(object)
    e, g, s = unit[0], unit[1], unit[5]
    assert isinstance(t, F)
    weights = np.array([8*(t-NODES[1])*(t-NODES[2]),
                        -16*t*(t-NODES[2]), 8*t*(t-NODES[1])], dtype=object)
    h = weights@unit[2:5]
    q = weights@unit[6:9]
    hi, lo = a
    # The error norm squared is ||w||^2 - <b e, g> since the exact norm cancels.
    eps = -e@(hi-lo)@g
    center = correction = residual = F(0)
    for b, form in zip((1, -1), a):
        w = (b*e+g-s)*F(1, 2)
        eps += w@form@w
        z = w-t*h
        r = b*z-h+q
        center += b*z@form@z+t*h@form@h+2*((b*e-w)@form@h+w@form@q)
        res = r@form@r
        assert res >= 0
        den = 1+t*b
        correction += (t/den+(1-t)/(2*den**2))*res
        residual += res
    assert eps >= 0
    return center-correction-3*eps/(1-t), center+3*eps+residual/2


def bernstein(p, n):
    """Evaluate a polynomial of degree <= n in Bernstein coordinates on [0,1]."""
    def row(x):
        return [comb(n,k)*x**k*(1-x)**(n-k) for k in range(n+1)]
    m = [row(x)+[p(x)] for x in (F(j,n) for j in range(n+1))]
    for k in range(n+1):
        pivot = m[k][k]
        m[k] = [w/pivot for w in m[k]]
        for i in range(n+1):
            if i != k:
                m[i] = [u-m[i][k]*v for u, v in zip(m[i], m[k])]
    coeff = [r[-1] for r in m]
    for x in [F(1,19), F(4,7), F(13,14)]:
        assert p(x) == sum(u*v for u, v in zip(row(x), coeff))
    return coeff


def verify_weak(a, b):
    def p(x):
        t = x*TMAX
        gap = bounds(a, t)[0]-bounds(b, t)[1]
        return (1-t)*(1+t)**2*(gap-TARGET)
    controls = bernstein(p, 9)
    assert p(F(0)) < F(1,1000)  # These fields cannot certify 1/200 at t=0.
    print("Bernstein coefficients:", *(f"{float(v):.9f}" for v in controls))
    assert all(isinstance(v, F) and v > 0 for v in controls)
    for c in [F(1), F(101,100), F(11,10), F(3,2), F(2), F(3), F(5)]:
        t = (c-1)/(c+1)
        al, au = bounds(a, t)
        bl, bu = bounds(b, t)
        print("contrast", c, "M difference:", float(al-bu), float(au-bl))
    print("Certified M_A-M_B > 1/250 on the entire interval.")


def check():
    observations(*material("iso10"))
    m = 14
    verify_weak(*(gram(k, m, *weak_fields(k, m, NODES)) for k in [0, 1]))


if __name__ == "__main__":
    check()
