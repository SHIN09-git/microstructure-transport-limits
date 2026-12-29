"""Check the Bernstein algebra independently against the weighted trial norms."""

import unittest
from fractions import Fraction as F

from mix_trials import certify, forms, gap, gap_test, half, sqrt_up, value


class MixTests(unittest.TestCase):
    def setUp(self):
        self.left = F(3, 2), (F(1, 4), F(1, 9), F(9, 4), F(4, 9))
        self.right = F(8), (F(1, 9), F(4, 9), F(4), F(1, 9))

    def test_mixed_forms(self):
        u, v, _ = forms(self.left, self.right)
        a, _ = self.left
        b, _ = self.right
        for t in (F(0), F(1, 7), F(3, 5), F(1)):
            c = (1 - t) * a + t * b
            w = a * (1 - t) / c
            p = ((1 - t) / 2 + t / 3) ** 2 + ((1 - t) / 3 + 2 * t / 3) ** 2 / c
            r = (3 * w / 2 + 2 * (1 - w)) ** 2 + c * (2 * w / 3 + (1 - w) / 3) ** 2
            self.assertTrue(0 <= value(u, t) / c - p < F(1, 10**14))
            self.assertTrue(0 <= value(v, t) / c**2 - r < F(1, 10**14))
            for target in (F(-1, 500), F(1, 45)):
                check = gap_test(self.left, self.right, target)
                self.assertEqual(
                    value(check, t),
                    value(v, t) * c * (gap(self.left, self.right, t) - target),
                )

    def test_bisection(self):
        p = (F(1), F(-1, 3), F(1))
        l, r = half(p)
        self.assertEqual(certify(p), 2)
        for t in (F(0), F(1, 3), F(1)):
            self.assertEqual(value(l, t), value(p, t / 2))
            self.assertEqual(value(r, t), value(p, (t + 1) / 2))
        with self.assertRaises(AssertionError):
            certify((F(1), F(-1), F(1)))

    def test_outward_sqrt(self):
        for x in [F(1, 4), F(2), F(1, 10**42)]:
            r = sqrt_up(x)
            self.assertGreater(r**2, x)
            self.assertLessEqual((r - F(1, 10**16)) ** 2, x)


if __name__ == "__main__":
    unittest.main()
