"""Recompute fields used beyond the all-polynomial and edge-enriched bands."""

from fractions import Fraction as F

import numpy as np

from check10 import material, observations, scalar_symmetry
from edge_bounds import build, certified
from edge_modes import cache
from hpcheck import check_lower, reconcile, repair
from hpower import samples, trial
from replay_join import B_ZERO, ROWS, check
from wedge import bounds


def run():
    check()
    a, b = samples()
    masks = material("iso10")
    observations(*masks)
    for h, mask in zip((a, b), masks, strict=True):
        scalar_symmetry(mask)
        assert set(zip(*np.where(~h))) == mask
    # This recomputes the six trace bounds and A's high-phase energy.
    bounds(a, reconcile(a, trial(a, 20, False)))
    assert check_lower(b, repair(b, trial(b, 20, True))) > B_ZERO
    kit = cache(14, True)
    for _, _, _, _, _, c, beta, d, e in ROWS:
        alpha = F(beta, 10**6)
        j, z = build(b, 14, True, alpha, c, kit)
        r, s = certified(b, True, j, alpha, z)
        print("B", c, float(r), float(s), flush=True)
        assert r < F(d) and s < F(e)
    print("Checked the six fields used from contrast 85000 to the insulating limit.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    run()
