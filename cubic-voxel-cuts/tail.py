"""Explicit positive-conductivity extension of the split-star trial near insulation."""

from fractions import Fraction as F
import numpy as np
from hpcheck import (
    D,
    lift,
    norm_upper,
    local,
    bounded,
    check_upper,
    check_lower,
    reconcile,
    repair,
)
from hpower import samples, trial


def trace_data(h, u):
    assert check_upper(h, u) < F("0.359073")
    u = u.copy()
    u[:, :2, :2, :2] -= np.array([-D // 2, D // 2])[None, :, None, None]
    bounded(u)
    p = u.shape[1] - 1
    assert p == 16
    z = lift(lift(lift(u, 1), 2), 3)
    # Each Legendre coefficient has rounding error at most 1+7/6+(7/6)^2 < 4.
    assert np.max(np.abs(z)) < 2**48 and 4 * (p + 1) ** 3 < 2**15
    peaks = [sum(map(int, (np.abs(v) + 4).ravel())) for v in z]
    count = sum(
        (~np.roll(h, s, k))[h].astype(np.int64) for s in (-1, 1) for k in range(3)
    )
    m = F(sum(x * x for x in peaks), D**2 * h.size)
    n = F(sum(int(t) * x * x for t, x in zip(count, peaks)), D**2 * h.size)
    gu = F(0)
    for k in range(3):
        f = local(u, k)
        grad = f[:, 1:].copy()
        grad[:, 0] -= f[:, 0]
        gu += norm_upper(lift(lift(grad, 2), 3), 3)
    gu /= D**2 * h.size
    print(
        "peak sum, exposed peak sum, gradient",
        float(m),
        float(n),
        float(gu),
        flush=True,
    )
    assert m < F(".91") and n < F("1.93") and gu < F(".21")


def inequalities():
    h = F(1, 10**10)
    alpha = F(7, 10**6)
    # Bound e^23 by a partial sum to verify log(1/(2h))<23.
    total = term = F(1)
    for j in range(1, 35):
        term *= F(23, j)
        total += term
    assert total > 1 / (2 * h)
    # High region: F E + u grad F; then add (1-F)e.
    high = F(".359073") + 12 * alpha * F(".91") + 48 * 17**3 * h * alpha
    assert high < F(".36") and high + 8 * h + 16 * h * h < F(".359150")
    # Low region: extension times trace gradient, then trace times extension gradient.
    assert 3 * 17**2 * F(".21") < 14**2
    factor = 1 + (1 + alpha + alpha**2) / 3
    assert 4 * F("1.93") * factor * (1 / (2 * alpha) + 23) < 859**2
    bound = F(".359150") + (1 + 14 + 859) ** 2 * F(1, 10**10)
    assert F(".359236") - bound > F("0.000009")
    print("upper bound at 1e10", bound, float(bound))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    a, b = samples()
    trace_data(a, reconcile(a, trial(a, 16, False)))
    assert check_lower(b, repair(b, trial(b, 16, True))) > F(".359236")
    inequalities()
