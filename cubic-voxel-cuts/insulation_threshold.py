"""Rational checks for the uncertainty threshold, conditional on edge_gap and design."""

from fractions import Fraction as F

from replay_window import data, fixed


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    table = dict(data("design"))
    for r, target, threshold, tol in (
        (35, ".000387", ".363737", ".000193"),
        (40, ".000085", ".363796", ".000042"),
    ):
        a = fixed(table[1400], F(2000 - 20 * r), F(2000 - 20 * r))[0]
        b = fixed(table[2600], F(2000 + 20 * r), F(2000 + 20 * r))[1]
        assert b - a > F(target)
        assert a + F(tol) < F(threshold) < b - F(tol)
        print(
            "relative uncertainty %",
            r,
            "A below",
            float(a),
            "B above",
            float(b),
            "gap above",
            float(b - a),
        )
    # Fixed enclosures checked by edge_gap.py.
    assert F(".000387") > F(".359322") - F(".358978")
    lower = (F(".1934") / F(".1725")) ** 2
    upper = (F(".3149") / F(".0966")) ** 2
    assert (lower - 1) / (lower + 1) > F(".113")
    assert (upper - 1) / (upper + 1) < F(".828")
    print("Finite contrast beats insulation at 35% uncertainty.")
    print("Local threshold at insulation between 11.3% and 82.8%.")


if __name__ == "__main__":
    check()
