"""Exactly one non-translation difference remains for all binary triplet twins.

Uses no symmetry of A or B. Rotation is used to identify equivalent difference
tests only. Every linear inconsistency is checked by a left null vector mod 13.
"""

from collections import Counter, defaultdict
from itertools import permutations, product

import numpy as np

from fourth import GROUP, minus
from optimal_ray import symmetries
from ratio_lattice import BASE, COORD, projective, relation
from triple import quotient
from triple_size import delta, exceptions, spectral_types
from voxel_data import small

ROOTS = np.array([pow(2, j, 13) for j in range(12)], np.int64)
NEG = (-COORD % 12) @ BASE


def transform():
    assert sorted(ROOTS.tolist()) == list(range(1, 13)) and (2**4 - 2**2 + 1) % 13 == 0
    return ROOTS[(COORD @ COORD.T) % 12]


def nullspace(matrix):
    """Columns spanning the kernel over F_13, verified separately."""
    a = matrix % 13
    piv = []
    for c in range(a.shape[1]):
        j = len(piv)
        p = np.flatnonzero(a[j:, c])
        if not len(p):
            continue
        i = j + p[0]
        a[[j, i]] = a[[i, j]]
        a[j] = a[j] * pow(int(a[j, c]), -1, 13) % 13
        idx = np.flatnonzero(a[:, c])
        idx = idx[idx != j]
        a[idx] = (a[idx] - a[idx, c, None] * a[j]) % 13
        piv.append(c)
    free = sorted(set(range(a.shape[1])) - set(piv))
    k = np.zeros((a.shape[1], len(free)), np.int64)
    k[free] = np.eye(len(free), dtype=np.int64)
    k[piv] = -a[: len(piv), free] % 13
    return k


def possible_common(ids, ph):
    """If k is common nonzero, all shared pairs s,s-k must have equal labels."""
    ix = np.full(1728, -1, np.int64)
    ix[ids] = np.arange(len(ids))
    table = ix[(COORD[ids, None] - COORD[None]) % 12 @ BASE]
    conj = (5 * COORD % 12) @ BASE
    assert np.array_equal(conj[conj], np.arange(1728))
    # Evaluate the restrictions by batches; each output key stores 1728 bits.
    groups = defaultdict(list)
    for base in range(0, len(ph), 8192):
        piece = ph[base : base + 8192]
        st = np.arange(len(piece))
        u = np.zeros((1728, len(piece)), bool)
        for i, row in enumerate(table.T):
            if ix[i] >= 0:
                continue
            keep = st
            for j in np.flatnonzero(row >= 0):
                keep = keep[piece[keep, j] == piece[keep, row[j]]]
                if not len(keep):
                    break
            u[i, keep] = True
        u &= u[conj]
        for i, key in enumerate(np.packbits(u, axis=0).T):
            groups[key.tobytes()].append(base + i)
    for key, js in groups.items():
        yield np.flatnonzero(np.unpackbits(np.frombuffer(key, np.uint8))), js


def reject(s, q, Q):
    # D=B-A, C=A+B-1. At each site where D != 0, C must vanish.
    ids = np.array(sorted(s)) @ BASE
    d = np.array(delta(q), np.int64)
    D = Q @ d % 13
    assert np.array_equal(np.flatnonzero(D), ids)
    ph = projective(s, relation(s))
    assert np.all((ph >= 1) & (ph <= 13))
    # C_hat = D_hat*(r+1)/(r-1), including r=0 and infinity after reduction.
    factor = np.array(
        [0] + [(v + 1) * pow(v - 1, -1, 13) % 13 for v in ROOTS.tolist()[1:]] + [-1, 1],
        np.int64,
    )
    W = Q[NEG[d != 0]]
    known = W[:, ids]
    size = done = 0
    for U, js in possible_common(ids, ph):
        # Each candidate must solve M x + Y=0 for its column of Y.
        M = W[:, U]
        C = D[ids, None] * factor[ph[js].T] % 13
        Y = known @ C % 13
        space = nullspace(M.T)
        # Exhibit an annihilating row with nonzero pairing for every RHS.
        # Testing such witnesses works even if no rank calculation is trusted.
        assert space.dtype == np.int64 and np.all((space >= 0) & (space < 13))
        pairing = space.T @ Y % 13
        assert pairing.any(axis=0).all()
        used = np.unique(np.argmax(pairing != 0, axis=0))
        assert not (space[:, used].T @ M % 13).any()
        done += len(js)
        size += 1
    assert (
        len(ph) == done
        and (done, size)
        == {200: (6178, 274), 312: (91724, 1026), 336: (196, 51)}[len(s)]
    )
    print(
        "excluded by binary constraints",
        len(s),
        done,
        "cases in",
        size,
        "groups",
        flush=True,
    )


def translates(s, qs, Q):
    # Here phase translation on S leaves six frequencies to check.
    assert len(s) == 384 and relation(s).index() == 1728
    two = {minus(i, j) for i in s for j in s}
    x = set(GROUP) - s - two
    assert len(x) == 6 and x <= {minus(i, j) for i in two for j in s}
    ids = np.array(sorted(x)) @ BASE
    for q in qs:
        d = np.array(delta(q))
        M = Q[NEG[d != 0]][:, ids]
        assert nullspace(M).shape == (6, 0)
    print(
        "outside S and S-S:",
        len(x),
        "restriction has full rank for",
        len(qs),
        "differences",
    )


def orbit(q):
    a = np.array(q).reshape((3,) * 3)
    return {
        tuple(
            a.transpose(p)[tuple(slice(None, None, d) for d in flips)].ravel().tolist()
        )
        for p in permutations(range(3))
        for flips in product((-1, 1), repeat=3)
    }


def verify():
    by = spectral_types()
    rare = exceptions(by)
    groups = defaultdict(list)
    for s, qs in by.items():
        for q in qs:
            if q in rare:
                groups[len(s)].append((s, q))
    assert Counter({n: len(g) for n, g in groups.items()}) == {
        200: 12,
        288: 1,
        312: 1,
        336: 1,
        384: 4,
    }
    assert groups[288][0][1] == quotient()
    # The 13-direction kernel is invariant up to sign under every box symmetry.
    symmetries(10, small())
    assert {q for s, q in groups[200]} == orbit(groups[200][0][1])
    Q = transform()
    for n in (200, 312, 336):
        reject(*groups[n][0], Q)
    assert len({s for s, q in groups[384]}) == 1
    translates(groups[384][0][0], [q for s, q in groups[384]], Q)
    support = [p for p, v in zip(GROUP, delta(quotient()), strict=True) if v]
    assert len(support) == 288 and support[0] == (0, 3, 4)
    print("sole nontranslation stencil:", len(support), "sites, first", support[0])
    return support


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
