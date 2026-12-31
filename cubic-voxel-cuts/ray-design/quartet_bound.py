"""Global maximin over all real lines for the four 448-voxel specimens."""

from itertools import combinations, permutations, product

import numpy as np

from four_paths import N, rank_family
from minimax11 import exact
from quartet_ray import TARGET, check
from slab_screen import inputs, screen, sections


def differences():
    samples = rank_family()
    data = np.array([[a >> j & 1 for a in samples] for j in range(N**3)], np.int64)
    a = np.stack(
        [data[:, i] - data[:, j] for i, j in combinations(range(4), 2)], axis=-1
    )
    raw = a.reshape(N, N, N, 6)
    lookup = {row.tobytes() for row in a.T} | {(-row).tobytes() for row in a.T}
    assert len(lookup) == 12
    for axes in permutations(range(3)):
        for i, j, k in product((-1, 1), repeat=3):
            mould = raw.transpose((*axes, 3))[::i, ::j, ::k].reshape(-1, 6)
            assert {row.tobytes() for row in mould.T} | {
                (-row).tobytes() for row in mould.T
            } == lookup
    return np.pad(raw, ((0, 0), (0, 1), (0, 1), (0, 0)))


def bound():
    M = differences()
    planes = list(sections(N))
    a, b, left = screen(M, *inputs(planes, TARGET))
    count = sum(exact(M, planes[i], planes[j], TARGET) for i, j in left)
    assert (len(planes), a, b, len(left), count) == (4020, 12481, 88617, 7, 20)
    print(len(planes), a, b, len(left), count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
    bound()
