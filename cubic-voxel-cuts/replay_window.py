"""Read directed energy bounds and certify the reverse-phase contrast window."""

import csv
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

from mix_trials import certify, gap_test


def rows(name="window"):
    with (
        Path(__file__)
        .with_name(name + ".csv")
        .open(encoding="ascii", newline="") as stream
    ):
        for row in csv.DictReader(stream):
            p, c, alpha = (
                int(row["order"]),
                F(row["anchor"]),
                F(int(row["alpha_ppm"]), 10**6),
            )
            v = tuple(
                F(int(row[k]), 10**13) for k in ("u_high", "u_low", "r_high", "r_low")
            )
            assert p >= 2 and c > 1 and 0 <= alpha < 1 and min(v) > 0
            yield p, c, alpha, v


def data(name="window"):
    table = [(c, v) for p, c, alpha, v in rows(name)]
    assert all(a[0] < b[0] for a, b in pairwise(table))
    return table


def fixed(row, cmin, cmax):
    a, b, d, e = row
    return a + b / cmin, 1 / (d + e * cmax)


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    table = data()
    pairs = dict(table)
    for low, high, target in [
        (30, 180, ".00419"),
        (40, 110, ".00447"),
        (50, 86, ".00458"),
    ]:
        assert low in pairs and high in pairs
        count = 0
        for a, b in pairwise(table):
            if low <= a[0] < b[0] <= high:
                count += certify(gap_test(a, b, F(target)))
        print("gap >", target, "on", low, high, "panels", count)
    for c, r, threshold, tol in [
        (70, 0, ".38995", ".00231"),
        (350, 10, ".370667", ".0011"),
        (650, 20, ".36734", ".00047"),
    ]:
        left, right = fixed(pairs[c], c * F(100 - r, 100), c * F(100 + r, 100))
        print("nominal", c, "+/-", r, "%", float(left), float(right), flush=True)
        assert left + F(tol) < F(threshold) < right - F(tol)


if __name__ == "__main__":
    check()
