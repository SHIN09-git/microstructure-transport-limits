"""Analytic laminate and deliberately infeasible trials."""

import unittest
from fractions import Fraction as F

import numpy as np

from hpcheck import D
from weak_series import enclose, feasible


def laminate():
    # The field only varies in the normal direction, so projection
    # of any such axial field just subtracts its average.
    full = np.ones((4, 2, 2), bool)
    b = np.repeat([1, 1, 1, -1], 4).astype(np.int64)
    u = np.zeros((16, 3, 3, 3), np.int64)
    edge = np.array([0, 1, 2, 3, 0], np.int64) * (D // 2)
    for k in (0, 1):
        u[:, k, :2, :2] = np.repeat(edge[k : k + 4], 4)[:, None, None]
    j = np.zeros((16, 3, 3, 2, 2), np.int64)
    j[:, 0, :2, 0, 0] = D // 2
    return b, full, [u, -u // 2, u // 4], [j, j // 2, j // 4]


class SeriesTests(unittest.TestCase):
    def test_laminate(self):
        b, full, us, js = laminate()
        for factor in (8, 7):
            with self.subTest(eighths=factor):
                v = enclose(b, 2, full, [u * factor // 8 for u in us], js)
                for exact, lo, hi in [(F(-3, 8), *v[:2]), (F(3, 16), *v[2:])]:
                    self.assertLessEqual(lo, exact)
                    self.assertLessEqual(exact, hi)
                    if factor == 8:
                        self.assertLess(hi - lo, F(1, 1000000))

    def test_potential_seam(self):
        _, full, us, js = laminate()
        us[1][0, 0, 1, 0] += 1
        with self.assertRaises(AssertionError):
            feasible(full, 2, us, js)

    def test_flux_jump_with_zero_cell_divergence(self):
        _, full, us, js = laminate()
        js[2][0, 0, :2, 0, 0] += 1
        with self.assertRaises(AssertionError):
            feasible(full, 2, us, js)

    def test_interior_divergence(self):
        _, full, us, js = laminate()
        js[0][0, 1, 2, 0, 0] = 1
        with self.assertRaises(AssertionError):
            feasible(full, 2, us, js)


if __name__ == "__main__":
    unittest.main()
