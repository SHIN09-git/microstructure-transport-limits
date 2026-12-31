"""Fixed ray for the 448-voxel quartet. The upper bound is checked separately."""

from fractions import Fraction as F
from itertools import pairwise, product
from math import sqrt

from four_paths import N, high, rank_family
from spot import Ray, total, weights

RAY = Ray(F(9, 28), F(9, 28), F(100, 28), F(128, 28))
ORDER = (1, 3, 0, 2)
TARGET = (3784, 441)


def readings(ray=RAY, du=F(0), dv=F(0)):
    w = weights(ray, N, du, dv)
    return [total(w, high(a)) for a in rank_family()]


def margins(d):
    assert 0 <= d <= F(1, 4)
    grid = {u for j in range(-7, 8) if abs(u := F(j, 28)) <= d} | {-d, d}
    masks = [high(a) for a in rank_family()]
    values = []
    for u, v in product(grid, repeat=2):
        w = weights(RAY, N, u, v)
        values.append([total(w, masks[i]) for i in ORDER])
    known = min(y - x for row in values for x, y in pairwise(row))
    bounds = [(min(col), max(col)) for col in zip(*values, strict=True)]
    unknown = min(y[0] - x[1] for x, y in pairwise(bounds))
    return known, unknown


def exact(d):
    i = 56 * d
    if i <= 6:
        return F(8, 3) - 2 * i / 9, F(8, 3) - i / 3
    if i <= 8:
        return F(4, 3) - (i - 6) / 6, F(2, 3) - F(5, 18) * (i - 6)
    return 1 - F(5, 18) * (i - 8), F(1, 9) - F(7, 18) * (i - 8)


def check():
    expected = [F(16, 3), 0, F(8), F(8, 3)]
    assert readings() == expected
    assert F(8, 3) ** 2 * RAY.speed2 == F(*TARGET)
    # Common translation: breakpoints are integer multiples of 1/28.
    for i in range(-3, 4):
        assert readings(du=F(i, 28), dv=F(i, 28)) == expected
    for i in range(15):
        d = F(i, 56)
        assert margins(d) == exact(d)
    assert margins(F(29, 140))[0] == margins(F(29, 196))[1] == 0
    assert margins(F(1, 10))[1] == F(4, 5)
    print("readings in x units", expected, "spacing", sqrt(F(*TARGET)))
    print("at 0.1 offset, unobserved position, gap", float(F(4, 5)) * sqrt(RAY.speed2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
