"""Read an exact contrast, get a sufficient direction and decision thresholds.

The table is checked by check_known.py. No SciPy, NumPy or external files
are needed here. All input and decisions use rational arithmetic.
"""

from argparse import ArgumentParser
from decimal import ROUND_FLOOR, Decimal, localcontext
from fractions import Fraction as F
from math import isqrt
from typing import NamedTuple

ORDER = (0, 2, 1, 3)


class Segment(NamedTuple):
    start: int
    end: int | None
    direction: tuple
    potential_d: int
    current_d: int
    margin: int
    rows: tuple

    def coefficients(self):
        for u, v, r, c in self.rows:
            yield F(u, 10**11), F(v, 10**6), F(r, 10**6), F(c, 10**8)


SEGMENTS = (
    Segment(
        90,
        100,
        (2, 3, 2),
        100,
        100,
        6,
        (
            (106746758, 14358654, 101053747, 137944648),
            (344873736, 18045323, 83913908, 97858291),
            (470740190, 22167434, 85849611, 49678928),
        ),
    ),
    Segment(
        100,
        150,
        (1, 2, 1),
        100,
        125,
        14,
        (
            (109128944, 14669261, 104341840, 127977560),
            (344599494, 19207136, 85997678, 89992673),
            (478456009, 23464647, 92658418, 41937079),
        ),
    ),
    Segment(
        150,
        200,
        (0, 1, 0),
        160,
        200,
        22,
        (
            (92990087, 27679609, 78524119, 115078018),
            (261332235, 45686345, 82140476, 79937572),
            (362480414, 51668628, 106302521, 36288709),
        ),
    ),
    Segment(
        200,
        400,
        (0, 1, 0),
        250,
        250,
        37,
        (
            (59304705, 41156543, 81230899, 113610999),
            (174244557, 80792058, 87671279, 77000161),
            (254337836, 95486034, 120282541, 28608642),
        ),
    ),
    Segment(
        400,
        800,
        (0, 1, 0),
        500,
        500,
        99,
        (
            (29593385, 78292386, 88053306, 111190485),
            (89776619, 187329766, 104959212, 71086526),
            (139492155, 242217211, 167768899, 11875064),
        ),
    ),
    Segment(
        800,
        None,
        (0, 1, 0),
        0,
        800,
        125,
        (
            (29643700574, 16522460, 91284332, 110563196),
            (91270445369, 27434652, 115634969, 69063389),
            (149748392868, 45490068, 198454693, 5857280),
        ),
    ),
)


class Plan(NamedTuple):
    direction: tuple
    error: F
    cuts: tuple
    intervals: tuple

    def identify(self, reading):
        """Return the rank, or None when outside all error-expanded envelopes."""
        x = F(str(reading))
        for i, (a, b) in zip(ORDER, self.intervals, strict=True):
            if a - self.error <= x <= b + self.error:
                return i
        return None


def plan(contrast):
    rho = F(str(contrast))
    if rho < SEGMENTS[0].start ** 2:
        raise ValueError("this table requires contrast >= 8100")
    s = next(q for q in reversed(SEGMENTS) if rho >= q.start**2)
    # Bracket sqrt(rho) even away from integral squares.
    scale = 10**14
    k = isqrt(rho.numerator * scale**2 // rho.denominator)
    dl = F(k, scale)
    dr = dl if dl**2 == rho else F(k + 1, scale)
    assert dl**2 <= rho <= dr**2
    error = F(s.margin, 1000) / dr
    lows = [F(0)]
    highs = []
    cuts = []
    for a, b, r, c in s.coefficients():
        top = (a if s.potential_d else a / dl) + b / rho
        bottom = 1 / (r + c * dr)
        if bottom - top <= 2 * error:
            raise ArithmeticError("insufficient separation")
        highs.append(top)
        lows.append(bottom)
        cuts.append((top + bottom) / 2)
    highs.append((7 + 20 / rho) / 27)
    intervals = tuple(zip(lows, highs, strict=True))
    assert all(a <= b for a, b in intervals)
    return Plan(s.direction, error, tuple(cuts), intervals)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("contrast", help="known conductivity ratio, at least 8100")
    parser.add_argument(
        "reading", nargs="?", help="conductivity divided by the high-phase value"
    )
    args = parser.parse_args()
    p = plan(args.contrast)
    with localcontext() as ctx:
        ctx.prec = 12
        ctx.rounding = ROUND_FLOOR
        error = Decimal(p.error.numerator) / Decimal(p.error.denominator)
    print("Direction", p.direction, "absolute error <=", error)
    for i, (a, b) in zip(ORDER, p.intervals, strict=True):
        print(f"R{i} {float(a):.12g} to {float(b):.12g}")
    print("Thresholds", *(f"{float(t):.12g}" for t in p.cuts))
    if args.reading is not None:
        which = p.identify(args.reading)
        print("outside the error envelopes" if which is None else f"R{which}")
