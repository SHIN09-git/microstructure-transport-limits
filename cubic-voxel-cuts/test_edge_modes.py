"""Compare rational energy tables with tensor and sector Gauss-Jacobi integration."""

import unittest
from fractions import Fraction as F
from itertools import product

import numpy as np

import edge_modes as search
from edge_bounds import components, incidences
from edge_integrals import tables
from hpower import samples


class TestLocalIntegrals(unittest.TestCase):
    def test_edges(self):
        for h in samples():
            keys, blocks = incidences(h)
            count, mapped = search.topology(h)
            self.assertEqual(count, len(keys))
            self.assertEqual(count, 60)
            self.assertEqual(dict(blocks), dict(mapped))
            self.assertEqual(sum(map(len, blocks.values())), 240)
            self.assertTrue(any(len(v) == 3 for v in blocks.values()))

    def test_face_values(self):
        r = np.linspace(0.001, 0.999, 19)
        for a in (0.0025, 0.15):
            v = search.shape(r, 0 * r, a, False)[0]
            for q in (False, True):
                np.testing.assert_allclose(search.shape(r, 0 * r, a, q)[0], v)
                np.testing.assert_allclose(
                    search.shape(0 * r, r, a, q)[0], (-1 if q else 1) * v
                )
                np.testing.assert_allclose(search.shape(r * 0 + 1, r, a, q)[0], 0)
            np.testing.assert_allclose(search.shape(r, r, a, True)[0], 0, atol=1e-15)

    def test_tensor_and_rotations(self):
        rng = np.random.default_rng(11236)
        for p, a in ((5, F(1, 8)), (8, F(2547, 1000000))):
            for dual, turn in product((False, True), repeat=2):
                same, pair, C = tables(p, dual, a, turn)
                for exact, numeric in [(same, search.gram), (pair, search.pair_gram)]:
                    self.assertTrue(all(isinstance(x, F) for x in exact.flat))
                    self.assertTrue(np.array_equal(exact.T, exact))
                    np.testing.assert_allclose(
                        exact.astype(float),
                        numeric(p, dual, float(a), turn),
                        atol=1e-10,
                        rtol=1e-10,
                    )
                M = search.m2(p, dual, float(a), turn)
                for k, s, t in product(range(3), (1, -1), (1, -1)):
                    e = 0, k, s, t
                    f = search.edge_load(search.orient(M, dual, e), dual, p)
                    u = rng.integers(-100, 101, size=f.shape[:-1])
                    numerical = u.ravel() @ f.reshape(u.size, -1)
                    rational = sum(
                        l.ravel() @ w.reshape(-1, len(r)).astype(object) @ r
                        for w, (l, r) in zip(components(u, dual, e), C, strict=True)
                    )
                    np.testing.assert_allclose(
                        rational.astype(float), numerical, atol=1e-10, rtol=1e-10
                    )


if __name__ == "__main__":
    unittest.main()
