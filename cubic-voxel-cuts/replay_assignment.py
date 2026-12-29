"""Rational replay of the phase-assignment comparison on all contrasts."""

import csv
import itertools
from fractions import Fraction as F
from pathlib import Path

D = F(4 * 436 * 564, 3 * 10**6)
TARGET = F(1, 1120)
A_ZERO = F(".0528"), F(".35885")
A_N_MIN = F(".083175")
B_N_MAX = F(".090733")
A_N_MAX = F(".083370")
B_N_MIN = F(".090539")


def rows():
    with (
        Path(__file__)
        .with_name("assignment.csv")
        .open(newline="", encoding="ascii") as stream
    ):
        data = csv.reader(stream)
        next(data)
        for t, p, *v in data:
            assert len(v) == 4
            yield F(t), int(p), tuple(map(F, v))


def transform(t, pair):
    # The sum consists of two normalized conductivities, high phase = 1.
    u = t * t
    n = (1 - u * D - (1 + t) * sum(pair) / 2) / u**2
    assert n > 0
    return 1 / n + u / D


def nodes():
    yield F(0), 1 / A_N_MAX, 1 / B_N_MIN
    for t, p, v in rows():
        yield t, transform(t, v[:2]), transform(t, v[2:])
    yield F(1), transform(F(1), A_ZERO), None


def intervals():
    data = list(nodes())
    for (a, L, R), (b, M, _) in itertools.pairwise(data):
        # Lower affine chord of F_A in t^2, constant upper bound R for F_B.
        assert 0 <= a < b <= 1 and L >= M > R > b * b / D
        factor = min((1 + a) ** 3 * (L - R), (1 + b) ** 3 * (M - R))
        value = factor / (8 * (L - a * a / D) * (R - a * a / D))
        yield a, b, value


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    table = list(intervals())
    assert len(table) == 14
    for a, b, v in table:
        print(a, b, "quartic margin", float(v))
        assert v > TARGET
    # On the first interval keep the exact zero-contrast intercepts.
    # Worst-case endpoint difference after clearing the two denominators.
    _, (end, bound, _), *_ = nodes()
    assert (1 + end) ** 3 * (bound - 1 / B_N_MIN) > 1 / A_N_MIN - 1 / B_N_MIN
    sharp_lo = (B_N_MIN - A_N_MAX) / 8
    sharp_hi = (B_N_MAX - A_N_MIN) / 8
    assert sharp_lo > TARGET and min(v for _, _, v in table[1:]) > sharp_hi
    print("Certified strict improvement over the limiting coefficient.")
    print("Infimum lies in", float(sharp_lo), float(sharp_hi))


if __name__ == "__main__":
    check()
