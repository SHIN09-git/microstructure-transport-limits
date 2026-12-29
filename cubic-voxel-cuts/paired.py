"""Distinguish A and B with two readouts at unknown contrasts of at least 30."""

from fractions import Fraction as F

from replay_window import data

# Maximum multiplicative mismatch -> weight, threshold, allowed absolute error.
RULES = {
    F(1): (F(".37"), F(".35138"), F(".005")),
    F("1.05"): (F(".382"), F(".3492"), F(".0038")),
    F("1.10"): (F(".392"), F(".34725"), F(".0027")),
    F("1.15"): (F(".402"), F(".34538"), F(".0016")),
    F("1.20"): (F(".412"), F(".34381"), F(".0008")),
}
A_FLOOR = F(".05282")
B_COEFF = F("17.343")
B_FLOOR = F(".35923")


def identify(marked, complement, ratio=1):
    """Inputs are normalized decimal strings, integers or Fractions."""
    weight, cut, _ = RULES[F(str(ratio))]
    score = F(str(complement)) - weight * F(str(marked))
    if score == cut:
        raise ValueError(
            "A tie is inconsistent with the stated model and error budget."
        )
    return "A" if score < cut else "B"


def witnesses():
    original = data("paired")
    swapped = data()
    xa = [v[2:] for _, v in original] + [(1 / A_FLOOR, F(0))]
    xb = [v[:2] for _, v in original] + [(F(0), B_COEFF)]
    ya = [v[:2] for _, v in swapped]
    yb = [v[2:] for _, v in swapped] + [(1 / B_FLOOR, F(0))]
    return xa, xb, ya, yb


def at(rows, c, flux):
    def cost(row):
        a, b = row
        return a + b * c if flux else a + b / c

    return min(rows, key=cost)


def covers(potentials, fluxes, pm, fm, level, left, right, depth=0):
    """Prove pm U(c) - fm / R(c) < level, using fixed witnesses on each panel."""
    mid = (left + right) / 2
    p, q = at(potentials, mid, False)
    d, e = at(fluxes, mid, True)
    assert min(p, q, d, e) >= 0 and d > 0 and min(pm, fm) > 0
    if all((pm * (p + q / c) - level) * (d + e * c) < fm for c in (left, right)):
        return 1
    assert depth < 24, (left, right, pm, fm, level)
    return sum(
        covers(potentials, fluxes, pm, fm, level, x, y, depth + 1)
        for x, y in ((left, mid), (mid, right))
    )


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    xa, xb, ya, yb = witnesses()
    tail = F(8000)
    for ratio, (weight, cut, noise) in RULES.items():
        margin = noise * (1 + weight)
        a = cut - margin
        b = cut + margin
        # The smaller actual contrast is c. In the adverse direction
        # one flux must withstand a contrast of ratio*c.
        ac = covers(ya, [(d, e * ratio) for d, e in xa], 1, weight, a, F(30), tail)
        bc = covers(xb, [(d, e * ratio) for d, e in yb], weight, 1, -b, F(30), tail)
        p, q = at(ya, tail, False)
        assert p + q / tail - weight * A_FLOOR < a
        assert B_FLOOR - weight * B_COEFF / tail > b
        print(
            "ratio",
            ratio,
            "A below",
            float(a),
            "B above",
            float(b),
            "panels",
            ac,
            bc,
            "plus tail",
        )
        print("allowed error per readout", float(noise))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "readings",
        nargs="*",
        type=F,
        help="First marked, then complementary high phase",
    )
    parser.add_argument(
        "--ratio",
        type=F,
        choices=list(RULES),
        default=F(1),
        help="Upper bound on larger / smaller contrast",
    )
    args = parser.parse_args()
    if not args.readings:
        check()
    elif len(args.readings) == 2:
        print(identify(*args.readings, ratio=args.ratio))
    else:
        parser.error("Provide either two normalized readouts or no readouts.")
