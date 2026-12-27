"""Rational potential and resistance envelopes on phase-interchanged cells."""

import numpy as np
from hpower import trial, scalar, vector, samples
from hpcheck import check_upper, check_lower, reconcile, repair


def pair(p, c, kit):
    a, b = samples()
    full = np.ones_like(a)

    def field(h, dual):
        return trial(
            full,
            p,
            dual,
            kit[dual],
            tol=2e-6,
            verbose=False,
            conductivity=np.where(h, 1.0, 1 / float(c)),
        )

    u = reconcile(full, field(a, False))
    A, B = check_upper(full, u, a.ravel())
    del u
    j = repair(full, field(b, True))
    C, D = check_lower(full, j, b.ravel())
    assert min(A, B, C, D) > 0
    return A, B, C, D


def separation(row, c):
    a, b, d, e = row
    return 1 / (d + e * c) - (a + b / c)


def run():
    from replay_band import rows, check
    from check10 import observations, material, scalar_symmetry

    a, b = material("iso10")
    observations(a, b)
    scalar_symmetry(a)
    scalar_symmetry(b)
    prev = None
    for p, c, _, __, upper in rows():
        if p != prev:
            kit = (scalar(p), vector(p))
            prev = p
        values = pair(p, c, kit)
        assert all(x <= y for x, y in zip(values, upper)), (p, c, values, upper)
        print(p, c, "anchor separation", float(separation(values, c)), flush=True)
    check()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    run()
