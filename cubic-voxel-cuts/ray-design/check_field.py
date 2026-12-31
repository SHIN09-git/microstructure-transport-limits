"""Exact local trace tests and a global affine-field control. Standard library."""

from fractions import Fraction as F
from itertools import product

from edge_trial import P, Z, form, profiles
from vertex_field import P26, SCALE, Energy, geometry, mixed, star, verify_field


def check_incidence():
    for bits in range(256):
        _, entries = star(bits)
        face = {}
        sector = {}
        for h, c, f, e, i in entries:
            face.setdefault((f, e), []).append((h, i))
            sector.setdefault((c, e), []).append((h, i))
        assert len(face) == len(sector) == 24
        for pair in face.values():
            (_, a), (_, b) = pair
            assert a == b  # t=0, the W trace agrees
        for pair in sector.values():
            (h, a), (k, b) = pair
            assert h == k
            if h:
                assert a == b  # t=1, the high-side W need not vanish


def check_affine():
    """B is the trace of the exact affine function, D undoes it at the vertex."""
    eps = F(1, 400)
    H, L = profiles(eps)
    for u, v in product((H, L, P, Z), repeat=2):
        assert 2 * mixed(u, v, 0, 0) == form(u, v)
    load = (2, -1, 3)
    rank = 1
    labels, obs = geometry(rank)
    zero = dict.fromkeys(labels, 0)
    keys = list(labels)
    adjustment = [
        -(SCALE // 2) * sum(x * y for x, y in zip(t, load, strict=True)) for t in P26
    ]
    corrections = {}
    for rows in obs.values():
        for v, ids in rows:
            corrections[v] = {
                keys[j]: adjustment[i] if i < 26 else 0 for i, j in enumerate(ids)
            }
    energy = verify_field(rank, eps, load, zero, corrections)
    assert energy == Energy(F(7, 27), F(20, 27))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check_incidence()
    check_affine()
    print("256 vertex patterns, local integrals and affine energy checked")
