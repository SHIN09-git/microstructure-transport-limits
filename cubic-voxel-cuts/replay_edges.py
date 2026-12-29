"""Rational interval coverage, conditional on the energy envelopes in edge-band.csv."""

import csv
from fractions import Fraction as F
from pathlib import Path


def rows():
    with Path(__file__).with_name("edge-band.csv").open(encoding="ascii") as src:
        for r in csv.DictReader(src):
            vals = [
                F(int(r[k]), 10**13) for k in ("u_high", "u_low", "r_high", "r_low")
            ]
            yield (
                int(r["order"]),
                int(r["anchor"]),
                F(int(r["alpha_ppm"]), 10**6),
                int(r["left"]),
                int(r["right"]),
                tuple(vals),
            )


def check():
    end = 54
    margin = F(1, 10000)
    for p, c, alpha, left, right, coeff in rows():
        assert left == end and left < right and left <= c <= right
        assert p >= 2 and 0 < alpha < 1 and min(coeff) > 0
        a, b, d, e = coeff
        for t in (left, right):
            assert (a + b / t + margin) * (d + e * t) < 1, (p, c, t)
        end = right
    assert end == 65000
    print(f"Conditional on the mixed field bounds: K_B - K_A > {margin} on [54,{end}].")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
