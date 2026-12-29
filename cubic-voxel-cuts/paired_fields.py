"""Verify the additional fields when the 436 marked voxels conduct at one."""

from fractions import Fraction as F

import numpy as np

from check10 import DEN, verify
from hpcheck import check_lower, check_upper, reconcile, repair
from hpower import samples, scalar, trial, vector
from paired import A_FLOOR, B_COEFF, B_FLOOR, check
from replay_window import rows


def run():
    check()
    lo, up = verify("iso10", 436, 1, 3045)
    assert F(lo[0][0], DEN) > A_FLOOR
    assert F(up[0][0], DEN) < B_COEFF
    a, b = samples()
    assert check_lower(b, repair(b, trial(b, 16, True))) > B_FLOOR
    full = np.ones_like(a)
    p = 7
    kits = scalar(p), vector(p)
    for order, c, alpha, coeff in rows("paired"):
        assert alpha == 0 and order == p
        for dual, high in [(False, ~b), (True, ~a)]:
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
                values = check_lower(full, repair(full, y), high.ravel())
                target = coeff[2:]
            else:
                values = check_upper(full, reconcile(full, y), high.ravel())
                target = coeff[:2]
            assert all(0 < x < t for x, t in zip(values, target, strict=True))
            print(
                "marked",
                c,
                "flux" if dual else "potential",
                *map(float, values),
                flush=True,
            )
    print("Run window_fields.py for the complementary assignment.")


if __name__ == "__main__":
    run()
