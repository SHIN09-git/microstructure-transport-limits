"""A maximin ray over all registered side-12 projection-and-triplet ambiguities."""

from fractions import Fraction as F
from itertools import permutations, product

import numpy as np

from minimax11 import all_ties
from slab_screen import inputs, screen, sections
from spot import Ray
from triple import quotient
from triple_size import delta, spectral_types, translations

TARGET = F(3660976, 10323369)


def differences():
    legal, _ = translations(spectral_types())
    assert len(legal) == 59 and quotient() in legal

    def key(row):
        x = sum(1 << i for i, a in enumerate(row) if a == 1)
        y = sum(1 << i for i, a in enumerate(row) if a == -1)
        return x.bit_count(), x, y

    rows = sorted(map(delta, legal), key=key)
    a = np.ascontiguousarray(np.array(rows, dtype=np.int64).T)
    raw = a.reshape(12, 12, 12, 59)
    lookup = {r.tobytes() for r in a.T} | {(-r).tobytes() for r in a.T}
    assert len(lookup) == 118
    for axes in permutations(range(3)):
        for i, j, k in product((-1, 1), repeat=3):
            moved = raw.transpose((*axes, 3))[::i, ::j, ::k].reshape(-1, 59)
            assert {r.tobytes() for r in moved.T} | {
                (-r).tobytes() for r in moved.T
            } == lookup
    return np.pad(raw, ((0, 0), (0, 1), (0, 1), (0, 0)))


def verify():
    M = differences()
    planes = list(sections(12))
    value = TARGET.numerator, TARGET.denominator
    # A strict slack in the screen preserves EVERY equality case at TARGET.
    cut = F(1191, 2000) ** 2
    assert 0 < cut < TARGET
    a, b, left = screen(M, *inputs(planes, (cut.numerator, cut.denominator)))
    print(
        "section count, first survivors, triangle pairs, final survivors",
        len(planes),
        a,
        b,
        len(left),
        flush=True,
    )

    count, faces = all_ties(M, planes, left, value)
    assert (len(planes), a, b, len(left), count) == (4020, 473754, 16911360, 22, 70)
    print("affine cells", count, "squared gap at most", TARGET)
    p, q = F(7, 27), F(7, 51)
    edge = (Ray(p, q, F(132, 27), F(355, 51)), Ray(p, q, F(133, 27), F(355, 51)))
    reflected = tuple(
        sorted(Ray(p, q, 12 - r.b - 12 * p, 12 - r.c - 12 * q) for r in edge)
    )
    assert faces == {edge, reflected} | {(r,) for r in edge + reflected}
    assert TARGET == edge[0].speed2 * F(4, 7) ** 2
    print("exact optimal intercept segments", edge, reflected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
