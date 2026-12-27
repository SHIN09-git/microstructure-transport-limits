"""Cross-check integer cell integrals by an independent 27-node Simpson rule."""
from fractions import Fraction
from itertools import product
from math import prod
import unittest
import numpy as np
from check10 import material, CELL
from integrate10 import D, gram


class Cubature(unittest.TestCase):
    def test_mixed(self):
        rng = np.random.default_rng(135)
        u, a, b, c = rng.integers(-60, 61, (4,10,10,10), dtype=np.int64)
        mu = np.array([7, -5, 8])
        got = gram(1, 1, [u/D], [(np.array([a,b,c])/D, mu/D)])

        def back(v, k):
            return v-np.roll(v, 1, k)
        faces = [mu[0]+back(c,1)-back(b,2),
                 mu[1]+back(a,2)-back(c,0),
                 mu[2]+back(b,0)-back(a,1)]
        material_b = material("iso10")[1]
        phase = np.array([p in material_b for p in CELL])
        # Simpson on 0,1/2,1. Multiply all fields by 4D before integration.
        out = np.zeros((2,3,3), dtype=np.int64)
        for x in product(range(3), repeat=3):
            weight = prod((1,4,1)[i] for i in x)
            for k in range(3):
                du = np.zeros_like(u)
                for corner in product((0,1), repeat=3):
                    w = prod((2-r,r)[s] for i,(s,r) in
                             enumerate(zip(corner,x)) if i != k)
                    du += (2*corner[k]-1)*w*np.roll(u, tuple(-j for j in corner), (0,1,2))
                j = 2*(x[k]*faces[k]+(2-x[k])*np.roll(faces[k],1,k))
                y = np.array([np.full_like(u, (k == 0)*4*D), du, j]).reshape(3,-1)
                for i, select in enumerate([phase, ~phase]):
                    z = y[:,select]
                    out[i] += weight*(z@z.T)
        expected = out.astype(object)*Fraction(1, 6**3*1000*(4*D)**2)
        np.testing.assert_array_equal(got, expected)

    def test_cap(self):
        with self.assertRaises(AssertionError):
            gram(1, 1, [np.full((10,)*3, 2.**32)], [])


if __name__ == "__main__":
    unittest.main()
