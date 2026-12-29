"""Check the published rounding rule and adversarial signs of the two errors."""

import unittest
from fractions import Fraction as F

from paired import RULES, check, identify
from replay_window import data, fixed


class TestPaired(unittest.TestCase):
    def test_cover(self):
        check()

    def test_threshold(self):
        for ratio, (k, t, noise) in RULES.items():
            with self.subTest(ratio=ratio):
                x = F(".1")
                z = t + k * x
                with self.assertRaises(ValueError):
                    identify(x, z, ratio)
                self.assertEqual(
                    identify(
                        x - noise, z - (1 + k) * noise - 1 / F(10**9) + noise, ratio
                    ),
                    "A",
                )
                self.assertEqual(
                    identify(
                        x + noise, z + (1 + k) * noise + 1 / F(10**9) - noise, ratio
                    ),
                    "B",
                )

    def test_unknown_contrast_endpoints(self):
        # Independent endpoint evaluation using the same two certified
        # energy tables. The older, wider bounds at 30 have insufficient
        # precision to validate an error of .005 on both readings.
        hi = dict(data("peak"))
        for c in (F(30), F(100)):
            a = max(fixed(row, c, c)[1] for _, row in data("paired"))
            b = min(fixed(row, c, c)[0] for _, row in data("paired"))
            y_a = min(fixed(row, c, c)[0] for _, row in data())
            y_b = max(fixed(row, c, c)[1] for _, row in data())
            for ratio, (_, _, noise) in RULES.items():
                self.assertEqual(identify(a - noise, y_a + noise, ratio), "A")
                self.assertEqual(identify(b + noise, y_b - noise, ratio), "B")
            if c == 30:
                self.assertGreater(a, F(".18259"))
                self.assertLess(b, F(".15661"))
                self.assertLess(y_a, F(".41205"))
                self.assertGreater(y_b, F(".41633"))
        self.assertLess(fixed(hi[96], F(100), F(100))[0], F(".3862"))
        self.assertGreater(fixed(hi[30], F(30), F(30))[1], F(".4118"))


if __name__ == "__main__":
    unittest.main()
