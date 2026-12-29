"""Rebuild all four trial fields at each interior assignment node."""

import numpy as np

from check10 import DEN, verify
from hpcheck import check_lower, check_upper, reconcile, repair
from hpower import samples, scalar, trial, vector
from replay_assignment import A_N_MAX, A_N_MIN, A_ZERO, B_N_MAX, B_N_MIN, check, rows


def endpoints():
    from fractions import Fraction as F

    from weak_series import run

    xl, xu, yl, yu = run()
    assert A_N_MIN < xl <= xu < A_N_MAX and B_N_MIN < yl <= yu < B_N_MAX
    lo, _ = verify("iso10", 436, 1, 3045)
    assert F(lo[0][0], DEN) > A_ZERO[0]
    a, _ = samples()
    assert check_lower(a, repair(a, trial(a, 12, True))) > A_ZERO[1]


def interior():
    a, b = samples()
    full = np.ones_like(a)
    prev = None
    for t, p, row in sorted(rows(), key=lambda r: r[1]):
        if p != prev:
            kits = scalar(p), vector(p)
            prev = p
        c = (1 + t) / (1 - t)
        vals = []
        for dual, high, bound in zip(
            (True, True, False, False), (~a, a, ~b, b), row, strict=True
        ):
            y = trial(
                full,
                p,
                dual,
                kits[dual],
                tol=1.0e-6,
                verbose=False,
                conductivity=np.where(high, 1.0, float(1 / c)),
            )
            if dual:
                u, v = check_lower(full, repair(full, y), high.ravel())
                val = 1 / (u + v * c)
                assert val > bound
            else:
                u, v = check_upper(full, reconcile(full, y), high.ravel())
                val = u + v / c
                assert val < bound
            vals.append(val)
        print("checked", t, *map(float, vals), flush=True)


if __name__ == "__main__":
    check()
    endpoints()
    interior()
    print("Verified both endpoints and 52 interior fields.")
