"""Small rational replay. The four energy bounds themselves are checked by band.py."""

import csv
from pathlib import Path
from fractions import Fraction as F


def rows():
    with Path(__file__).with_name("band.csv").open(encoding="ascii") as src:
        for row in csv.DictReader(src):
            coeff = tuple(
                F(int(row[k]), 10**7) for k in ("u_high", "u_low", "r_high", "r_low")
            )
            yield (
                int(row["order"]),
                F(row["anchor"]),
                F(row["left"]),
                F(row["right"]),
                coeff,
            )


def check():
    end = F(3)
    margin = F(1, 10000)
    for p, c, x, y, coef in rows():
        assert end == x <= c <= y and y > x and min(coef) > 0
        a, b, d, e = coef
        for z in (x, y):
            assert (a + b / z + margin) * (d + e * z) < 1, (p, c, z)
        end = y
    assert end == 54
    print("Conditional on the field bounds: K_B - K_A > 1/10000 on [3,54].")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
