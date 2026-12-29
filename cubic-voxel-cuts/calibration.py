"""Certify the change of preference between nominal contrasts 70 and 350."""

from fractions import Fraction as F

from replay_peak import upper_rows
from replay_window import data, fixed


class Envelopes:
    def __init__(self):
        self.upper = upper_rows() + data("switch_upper")
        self.lower = data() + data("design") + data("switch_lower")

    def conductivity(self, name, c):
        assert c >= 1 and name in ("A", "B")
        potential, flux = self.lower, self.upper
        if name == "B":
            potential, flux = flux, potential
        lo = max(fixed(v, c, c)[1] for _, v in flux)
        hi = min(fixed(v, c, c)[0] for _, v in potential)
        assert lo <= hi
        return lo, hi

    def clearance(self, c, r):
        a, b = self.conductivity("A", c * (1 - r))
        x, y = self.conductivity("B", c * (1 + r))
        return x - b, y - a

    def difference(self, r):
        a, b = self.clearance(70, r)
        x, y = self.clearance(350, r)
        return a - y, b - x


def slopes(bounds):
    for name in ("A", "B"):

        def k(c, site=name):
            return bounds.conductivity(site, F(c))

        lo = (k(30)[0] - k(49)[1]) / (F(1, 30) - F(1, 49))
        hi = (k(455)[1] - k(1200)[0]) / (F(1, 455) - F(1, 1200))
        print(name, "lower at 70, upper at 350", float(lo), float(hi))
        assert lo > F("1.20") and hi < F("3.84")


def check():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    b = Envelopes()
    slopes(b)
    from itertools import pairwise

    from mix_trials import certify, gap_test

    left, right = F(".020"), F(".046")
    # Refine the earlier peak using the new lower witness at 70.
    inside = F(".004831")
    uniform = F(".005138")
    assert b.clearance(70, F(0))[0] > inside > F(".94") * uniform
    for x, y in pairwise(upper_rows()):
        certify(gap_test(x, y, -inside if x[0] >= 180 else -uniform))
    assert b.clearance(70, F(0))[1] < F(".005067")
    vl, vu = b.clearance(350, F(0))
    assert F(".003856") < vl <= vu < F(".004260")
    assert b.difference(left)[0] > 0 and b.difference(right)[1] < 0
    assert b.clearance(350, right)[0] > 0
    print("Unique switch in", float(left), float(right))
    for c, left, right in [
        (70, F(".112"), F(".125")),
        (350, F(".267"), F(".313")),
        (2000, F(".413"), F(".602")),
    ]:
        lo, hi = b.clearance(c, left)[0], b.clearance(c, right)[1]
        print("loss of separation", c, float(left), float(right), float(lo), float(hi))
        assert lo > 0 > hi


if __name__ == "__main__":
    check()
