"""Exact continuous contrast bounds, given the checked phase-energy tables."""

from fractions import Fraction as F
from itertools import pairwise

from mix_trials import certify, gap_test, half
from replay_window import data, fixed

LOW = F(".004794")
HIGH = F(".00514")
TAIL = F(".35885")


def upper_rows():
    # Unit field and unit flux are admissible for both geometries.
    return [(F(1), (F(".564"), F(".436")) * 2), *data("peak")]


def prove_peak():
    high = upper_rows()
    assert {1, 30, 70, 240, 8000} <= dict(high).keys() and high[-1][0] == 8000
    count = 0
    for left, right in pairwise(high):
        limit = LOW if right[0] <= 30 or left[0] >= 240 else HIGH
        try:
            count += certify(gap_test(left, right, -limit))
        except AssertionError:
            print("failure on", left[0], right[0], "target", limit, flush=True)
            raise
    # Restrict the two panels touching the exclusion regions.
    values = dict(high)
    p = gap_test((F(30), values[30]), (F(42), values[42]), -LOW)
    for _ in range(3):
        p = half(p)[0]
    certify(p)  # [30,31.5]
    q = gap_test((F(180), values[180]), (F(240), values[240]), -LOW)
    certify(half(q)[1])  # [210,240]
    assert fixed(high[-1][1], F(8000), F(8000))[0] - TAIL < LOW
    pair = dict(data("design"))[70]
    a, b = fixed(pair, F(70), F(70))
    assert b - a > LOW > HIGH * F(93, 100)
    assert a + F(".00239") < F(".38994") < b - F(".00239")
    print("contrast 70", float(a), float(b), "gap >", float(b - a))
    print(
        "peak in",
        float(LOW),
        float(HIGH),
        "all maximizers in (31.5,210); panels",
        count,
    )


def overlap(rows, cmin, cmax):
    # For a nominal c anywhere in [cmin,cmax] and relative uncertainty 30%:
    # upper bound B(1.3c) at the left end and lower bound A(0.7c) at the right end.
    b = min(a + q / (F(13, 10) * cmin) for _, (a, q, _, _) in rows)
    a = max(1 / (d + e * F(7, 10) * cmax) for _, (_, _, d, e) in rows)
    return b - a


def prove_uncertainty():
    high = upper_rows()
    low = dict(data("design"))
    mid = dict(data("window"))
    # Compare two nominal designs at zero and 10% contrast uncertainty.
    u, l = fixed(dict(high)[350], F(350), F(350))
    assert u - l < F(".00461")
    b, a = fixed(dict(high)[70], F(77), F(63))
    x, y = fixed(mid[350], F(315), F(385))
    assert b - a < F(".00122") < F(".00220") < y - x
    print("10%: 70 upper", float(b - a), "350 lower", float(y - x))
    c = F(30)
    bounds = []
    while c < 240:
        end = min(F(240), c * F(101, 100))
        bounds.append(overlap(high, c, end))
        c = end
    print(
        "30%: overlap over", len(bounds), "intervals, worst upper", float(max(bounds))
    )
    assert max(bounds) < 0
    a = fixed(low[1400], F(1400), F(1400))[0]
    b = fixed(low[2600], F(2600), F(2600))[1]
    assert a + F(".000329") < F(".363693") < b - F(".000329")
    print("30%: 2000", float(a), float(b), "gap >", float(b - a))


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    prove_peak()
    prove_uncertainty()


if __name__ == "__main__":
    check()
