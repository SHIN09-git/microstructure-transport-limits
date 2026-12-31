"""Projective Fourier ratios for the remaining side-12 difference spectra.

A nonzero ratio carries an integer order at zeta-2 and an exponent in F13*.
These are additive, even when a Fourier coefficient reduces to zero. The order
need only be resolved into positive, zero, or negative to recover A+B on S.
"""

from fractions import Fraction
from itertools import combinations, product
from math import lcm

import numpy as np

from fourth import GROUP, Relations

COORD = np.array(GROUP, dtype=np.int64)
BASE = np.array((144, 12, 1), dtype=np.int64)


def orders(s, rel):
    """A common denominator times the rows of a rational nullspace basis."""
    free = [i for i in range(rel.n) if i not in rel.pivots]
    rows = []
    for i in range(rel.n):
        if i in free:
            rows.append([Fraction(i == k) for k in free])
        else:
            a = rel.pivots[i]
            rows.append(
                [
                    -sum(Fraction(v, a[i]) * rows[j][k] for j, v in a.items() if i != j)
                    for k in range(len(free))
                ]
            )
    scale = lcm(*(u.denominator for row in rows for u in row))
    v = np.array([[int(t * scale) for t in row] for row in rows], dtype=np.int64)
    return np.array([w * v[i] for i, w in (rel.keys[k] for k in sorted(s))])


def signs(s, rel):
    """Every possible sign pattern of a real solution, including the origin."""
    a = orders(s, rel)
    if len(s) == 312:
        assert a.shape == (312, 3)
        # Original free coordinates (u, v-u, u-w).
        a = a @ np.array([[1, 0, 0], [-1, 1, 0], [1, 0, -1]])
        assert abs(a).max() <= 1 and abs(a).sum(axis=1).max() <= 2
        dirs = np.array(list(product(range(-3, 4), repeat=3)))
    elif len(s) == 200:
        assert a.shape == (200, 2) and abs(a).max() <= 20
        rays = {(0, 0)}
        for x, y in a:
            rays.update(((y, -x), (-y, x)))
        rays = np.array(sorted(rays))
        # Each open sector contains the sum of its two boundary rays.
        dirs = np.vstack((rays, np.array([u + v for u, v in combinations(rays, 2)])))
    else:
        assert a.shape[1] == 0
        return np.zeros((1, len(s)), np.int8)
    return np.unique(np.sign(dirs @ a.T), axis=0).astype(np.int8)


def exponents(s, rel):
    """Enumerate all solutions mod 12 of the triangular equations."""
    # Reduce each coefficient before using a fixed-width integer.
    assert rel.n <= 168
    a = np.zeros((1, rel.n), np.int16)
    for i in range(rel.n):
        row = rel.pivots.get(i, {i: 0})
        v = np.zeros(rel.n, np.int16)
        for j, b in row.items():
            if j != i:
                assert j < i
                v[j] = b % 12
        x, y = np.where((a @ v[:, None] + (row[i] % 12) * np.arange(12)) % 12 == 0)
        a = a[x]
        a[:, i] = y
    return (
        np.array([w * a[:, i] for i, w in (rel.keys[k] for k in sorted(s))], np.int8)
        % 12
    )


def projective(s, rel):
    """1..11 means nontrivial 2**j. 12 and 13 mark zero and infinity."""
    residues = exponents(s, rel)
    directions = signs(s, rel)
    cache = {}
    records = []
    for v in directions:
        key = tuple(np.flatnonzero(v == 0).tolist())
        if key not in cache:
            if not key:
                cache[key] = np.zeros((1, 0), np.int8)
            else:
                b = residues[list(key)]
                # D has no zeros mod 13 on S. Equality at a unit is impossible.
                b = b[:, (b != 0).all(axis=0)].T.copy()
                # The rows are byte words. Deduplicate without sorting columns in Python.
                width = b.shape[1]
                cache[key] = (
                    np.unique(b.view(np.dtype((np.void, width))))
                    .view(np.int8)
                    .reshape(-1, width)
                )
        reduced = cache[key]
        if len(reduced):
            result = np.tile(np.where(v > 0, 12, 13).astype(np.int8), (len(reduced), 1))
            result[:, list(key)] = reduced
            records.append(result)
    cases = np.vstack(records)
    print(
        "support, real sign patterns, exponents, projective cases",
        len(s),
        len(directions),
        residues.shape[1],
        len(cases),
        flush=True,
    )
    return cases


def relation(s):
    r = Relations(s)
    r.use_triples(s)
    return r
