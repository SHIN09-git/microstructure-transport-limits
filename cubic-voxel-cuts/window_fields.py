"""Rebuild potential and flux witnesses from directed phase-energy tables."""

from itertools import groupby

import numpy as np

from check10 import material, observations, scalar_symmetry
from edge_bounds import build, certified
from edge_modes import cache
from hpcheck import check_lower, check_upper, reconcile, repair
from hpower import samples, scalar, trial, vector
from replay_window import check, rows


def verify(name="window", upper=False):
    h = list(samples())
    masks = material("iso10")
    observations(*masks)
    for cell, mask in zip(h, masks, strict=True):
        scalar_symmetry(mask)
        assert set(zip(*np.where(~cell))) == mask
    if upper:
        # Upper gap K_B - K_A calls for a B potential and an A flux.
        h.reverse()
    full = np.ones_like(h[0])
    count = 0

    def key(row):
        return row[0], bool(row[2])

    for (p, edges), group in groupby(sorted(rows(name), key=key), key=key):
        batch = list(group)
        for dual, high in zip((False, True), h, strict=True):
            kit = cache(p, dual) if edges else (vector if dual else scalar)(p)
            for _, anchor, alpha, bounds in batch:
                if edges:
                    poly, z = build(high, p, dual, alpha, float(anchor), kit)
                    values = certified(high, dual, poly, alpha, z)
                    del poly, z
                else:
                    field = trial(
                        full,
                        p,
                        dual,
                        kit,
                        tol=1.0e-6,
                        verbose=False,
                        conductivity=np.where(high, 1.0, float(1 / anchor)),
                    )
                    if dual:
                        values = check_lower(full, repair(full, field), high.ravel())
                    else:
                        values = check_upper(full, reconcile(full, field), high.ravel())
                    del field
                target = bounds[2:] if dual else bounds[:2]
                assert all(0 < x <= y for x, y in zip(values, target, strict=True)), (
                    anchor,
                    dual,
                    tuple(map(float, values)),
                    tuple(map(float, target)),
                )
                print(
                    "verified",
                    name,
                    anchor,
                    "flux" if dual else "potential",
                    *map(float, values),
                    flush=True,
                )
                count += 1
            del kit
    print("fields", name, count)


if __name__ == "__main__":
    check()
    verify()
