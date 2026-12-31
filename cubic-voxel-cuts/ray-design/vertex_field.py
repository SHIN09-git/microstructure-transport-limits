"""
Trial potentials in eight octants around each grid vertex.

The proposed numbers are integers. Integration, identification of boundary
traces and affine increments are independent of the optimization procedure.
"""

from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from typing import NamedTuple

from edge_limit import alternating
from edge_trial import P, Z, profiles
from four_paths import N, high, rank_family

SCALE = 1 << 24


def mixed(u, v, i, j):
    """Gradient product for (2s)^i u(r,t) and (2s)^j v(r,t) on one flag."""
    value = F(0)
    for (a, k, c), (b, l, d) in product(u, v):
        a, b = F(a), F(b)
        z = F(0)
        if a + b:
            z = (a - k) * (b - l) / (k + l + 1)
            if k * l:
                z += F(k * l, k + l - 1)
            z /= a + b
        z += (i - a) * (j - b) / ((2 + a + b) * (1 + k + l))
        value += z * c * d
    return value / (2 * (1 + i + j))


@cache
def local_form(eps, h, alt):
    """Basis order is 1,P,Z[,W] then the same terms times 2s."""
    H, L = profiles(eps)
    basis = [[(0, 0, F(1))], P, Z]
    if alt:
        basis.append(H + [(1, 0, -1)] if h else L + [(1, 0, -1), (1, 1, 1)])
    f = [(i, u) for i in (0, 1) for u in basis]
    return [[mixed(u, v, i, j) * (1 if h else eps**2) for j, v in f] for i, u in f]


P26 = sorted(
    (t for t in product(range(-1, 2), repeat=3) if any(t)),
    key=lambda t: -sum(map(abs, t)),
)
C = P26[:8]


def zero(c, i):
    return tuple(v if i != j else 0 for j, v in enumerate(c))


def flip(c, i):
    return tuple(v if i != j else -v for j, v in enumerate(c))


@cache
def star(bits):
    """For each flag return phase, cube, face, edge and optional amplitude."""
    h = {p: bool(bits >> i & 1) for i, p in enumerate(C)}
    entries = []
    markers = []
    for c in C:
        for i, j in permutations(range(3), 2):
            f = zero(c, i)
            e = zero(f, j)
            v = flip(c, i)
            w = flip(c, j)
            alt = h[c] == h[flip(w, i)] and h[v] == h[w] != h[c]
            label = None
            if alt:
                label = (e, c if h[c] else v)
                if label not in markers:
                    markers.append(label)
            entries.append(
                (
                    h[c],
                    P26.index(c),
                    P26.index(f),
                    P26.index(e),
                    None if label is None else 26 + markers.index(label),
                )
            )
    return markers, entries


def periodic_sum(n):
    def wrap(a, b):
        return tuple((x + y) % (2 * n) for x, y in zip(a, b, strict=True))

    return wrap


@cache
def geometry(rank):
    return layout(high(rank_family()[rank]), N)


def layout(mask, n):
    """Group vertices by their local 8-bit occupancy pattern."""
    wrap = periodic_sum(n)
    out = {}
    labels = {}
    for v in product(range(n), repeat=3):
        vertex = tuple(2 * i for i in v)
        pos = [wrap(vertex, t) for t in P26]
        bits = sum(1 << i for i in range(8) if tuple(x // 2 for x in pos[i]) in mask)
        markers, _ = star(bits)
        keys = pos + [(wrap(vertex, e), wrap(vertex, c)) for e, c in markers]
        seq = [labels.setdefault(p, len(labels)) for p in keys]
        out.setdefault(bits, []).append((v, seq))
    return labels, out


def magnitude(v):
    assert len(v) == 3 and all(type(a) is int for a in v)
    squared = sum(a * a for a in v)
    assert squared > 0
    return squared


class Energy(NamedTuple):
    solid: F
    matrix: F

    def at(self, eps):
        return self.solid + eps**2 * self.matrix

    def normalized(self, eps):
        return self.at(eps) / eps


def verify_field(rank, eps, load, periodic, correction):
    return energy_on(high(rank_family()[rank]), N, eps, load, periodic, correction)


def energy_on(mask, n, eps, load, periodic, correction):
    """Revisit the 48 tetrahedra at each vertex. Work only with integers here."""
    length2 = magnitude(load)
    assert all(type(v) is int for v in periodic.values())
    wrap = periodic_sum(n)
    crossings = {}
    for p, q, d in alternating(mask, n):
        c = tuple(2 * a + 1 for a in p)
        b = tuple(2 * a + 1 for a in q)
        e = wrap(c, d)
        assert e not in crossings
        crossings[e] = {c, b}
    tensors = {}
    tally = 0
    for v in product(range(n), repeat=3):
        vertex = tuple(2 * a for a in v)
        value = {}
        delta = correction[v]
        assert all(type(i) is int for i in delta.values())
        for offset in P26:
            p = wrap(vertex, offset)
            # A common additive constant at this vertex is immaterial.
            value[p] = periodic[p] + (SCALE // 2) * sum(
                a * b for a, b in zip(offset, load, strict=True)
            )
        for center in C:
            c = wrap(vertex, center)
            h = tuple(a // 2 for a in c) in mask
            for i, j in permutations(range(3), 2):
                f = wrap(vertex, zero(center, i))
                g = wrap(vertex, zero(zero(center, i), j))
                alt = g in crossings
                # Discard the constant coefficient only in the term with s^0.
                u = [0, value[f] - value[g], value[c] - value[g]]
                w = [delta[g], delta[f] - delta[g], delta[c] - delta[g]]
                if alt:
                    # On a low wedge use the high cell across this face.
                    anchor = (
                        c
                        if h
                        else tuple(
                            (2 * a - b) % (2 * n) for a, b in zip(f, c, strict=True)
                        )
                    )
                    assert anchor in crossings[g]
                    key = (g, anchor)
                    u.append(periodic[key])
                    w.append(delta[key])
                terms = [x + y for x, y in zip(u, w, strict=True)] + [-x for x in w]
                key = (h, alt)
                if key not in tensors:
                    tensors[key] = [[0] * len(terms) for _ in terms]
                for k, row in enumerate(tensors[key]):
                    a = terms[k]
                    for l in range(k + 1):
                        row[l] += a * terms[l]
                tally += alt
    assert tally == 16 * len(crossings)
    energy = [F(0), F(0)]
    for (h, alt), tensor in tensors.items():
        form = local_form(eps, h, alt)
        assert len(form) == len(tensor)
        for i, row in enumerate(tensor):
            for j in range(i + 1):
                energy[h] += (1 if i == j else 2) * row[j] * form[i][j]
    denom = n**3 * length2 * SCALE**2
    assert min(energy) >= 0 and max(energy) > 0
    return Energy(energy[1] / denom, energy[0] / (denom * eps**2))
