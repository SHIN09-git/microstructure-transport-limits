"""Reproduce the known-contrast envelopes over the full real half-line."""

from fractions import Fraction as F
from itertools import pairwise

from edge_trial import bernstein, denominator, rates
from fit_vertex import bounds
from flag_current import flux
from flag_potential import potential
from known import ORDER, SEGMENTS, plan
from vertex_field import magnitude

MU = F("1.0025")
PRIMAL = F("1.0023")


def check_rate(i, d, limit):
    e = F(1, d)
    num = bernstein(lambda t: rates(t)[i] * denominator(t), e)
    den = bernstein(denominator, e)
    assert min(den) > 0 and all(x < limit * y for x, y in zip(num, den, strict=True))


def check_segment(s):
    gaps = []
    w = s.direction
    for (i, j), (a, b, r, c) in zip(pairwise(ORDER), s.coefficients(), strict=True):
        assert min(a, b, r, c) > 0
        if s.potential_d:
            field = bounds(i, s.potential_d, [w])[0]
            assert field.solid <= a and field.matrix <= b
        else:
            assert w == (0, 1, 0)
            old = potential(i)
            assert old.core * PRIMAL <= a and old.regular <= b
        v = flux(j, w, weight=1 / s.current_d)
        assert v.work2 > 0
        assert v.regular * magnitude(w) <= r * v.work2
        assert v.core * MU * magnitude(w) <= c * v.work2
        for d in (s.start, s.end) if s.end else (s.start,):
            g = d / (r + c * d) - (a * d if s.potential_d else a) - b / d
            gaps.append(g)
    assert min(gaps) > F(s.margin, 500)
    print(s.start, s.end, w, "min normalized gap", float(min(gaps)), flush=True)


def check_table():
    assert SEGMENTS[0].start == 90
    assert SEGMENTS[-1].end is None and not SEGMENTS[-1].potential_d
    assert SEGMENTS[-1].start >= 400
    for p, q in pairwise(SEGMENTS):
        assert p.start < p.end == q.start and p.potential_d
    for s in SEGMENTS:
        assert s.margin >= 6
        for rho in (s.start**2, s.start**2 + F(1, 3), (s.end or 10**9) ** 2 - F(1, 10)):
            p = plan(rho)
            assert p.direction == s.direction
            for r, (a, b) in zip(ORDER, p.intervals, strict=True):
                assert p.identify(a - p.error) == p.identify(b + p.error) == r
            assert all(p.identify(x) is None for x in p.cuts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check_table()
    check_rate(0, 90, MU)
    check_rate(1, 400, PRIMAL)
    for s in SEGMENTS:
        check_segment(s)
