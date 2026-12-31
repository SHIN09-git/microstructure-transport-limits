"""Continuous high-phase and low-phase trial potential, with integer nodal values."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from typing import NamedTuple

from edge_limit import edge_solution
from four_paths import POINTS, N, components, high, rank_family

SHIFT = 1 << 25


def node(p):
    return tuple((2 * a + 1) for a in p)


def site(p):
    return tuple(a % (2 * N) for a in p)


def flags(c):
    """Each entry combines both ends of a physical edge in a cube."""
    for j, k in permutations(range(3), 2):
        for u, v in product((-1, 1), repeat=2):
            f = list(c)
            f[j] += u
            edge = f.copy()
            edge[k] += v
            yield tuple(f), tuple(edge)


def prescribed(mask, axis):
    _, G, z = edge_solution(mask, [axis])
    h = {}
    for (tree, _), (pot,) in zip(components(mask), z, strict=True):
        for p, loc in tree.items():
            h[p] = pot - loc[axis] - F(1, 2)
    for tree, _ in components(mask, 2):
        mean = sum(h[p] for p in tree) / len(tree)
        for p in tree:
            h[p] = 2 * round(SHIFT * (h[p] - mean) / 2)
    # Values stored below are periodic corrections to the affine function.
    fixed = {}
    incident = defaultdict(list)
    for p in sorted(mask):
        c = node(p)
        fixed[c] = h[p]
        for f, e in flags(c):
            val = h[p] + (c[axis] - f[axis]) * (SHIFT // 2)
            assert fixed.setdefault(site(f), val) == val
            incident[site(e)].append(h[p] + (c[axis] - e[axis]) * (SHIFT // 2))
    alt = set()
    for e, row in incident.items():
        if len(set(row)) > 1:
            assert len(row) == 4 and len(set(row)) == 2
            alt.add(e)
        assert sum(row) % len(row) == 0
        fixed[e] = sum(row) // len(row)
    return fixed, alt, G[0][0]


def minimize(fixed, edges, sweeps):
    """Gauss-Seidel only proposes integer trials. Accuracy is immaterial to validity."""
    rhs = Counter()
    nb = defaultdict(Counter)
    for (x, y, d), w in edges.items():
        if x not in fixed:
            rhs[x] += w * d
            nb[x][y] += w
        if y not in fixed:
            rhs[y] -= w * d
            nb[y][x] += w
    free = sorted(nb)
    val = {**fixed, **dict.fromkeys(free, 0)}
    rules = []
    for x in free:
        const = rhs[x] + sum(w * fixed.get(y, 0) for y, w in nb[x].items())
        active = [(y, w) for y, w in nb[x].items() if y not in fixed]
        rules.append((x, const, sum(nb[x].values()), active))
    for _ in range(sweeps):
        for x, b, m, taps in rules:
            s = b
            for y, w in taps:
                s += val[y] * w
            val[x] = (s + m // 2) // m
    return val


class Potential(NamedTuple):
    core: F
    regular: F

    def normalized_upper(self, eps, primal):
        return self.core * primal + eps * self.regular


def potential(rank, axis=1, sweeps=26):
    return potential_on(high(rank_family()[rank]), axis, sweeps)


def potential_on(mask, axis=1, sweeps=26):
    fixed, alt, G = prescribed(mask, axis)
    edges = Counter()

    def connect(x, y, w):
        edges[site(x), site(y), (y[axis] - x[axis]) * (SHIFT // 2)] += w

    hsum = lsum = cross = 0
    for p in POINTS:
        c = node(p)
        for f, e in flags(c):
            if site(e) in alt:
                d = fixed[site(f)] - fixed[site(e)] + (f[axis] - e[axis]) * (SHIFT // 2)
                if p in mask:
                    hsum += d * d
                else:
                    lsum += d * d
                    # Both faces give opposite d for the same (c,e).
                    cross += d
                    connect(c, e, 14)
            elif p not in mask:
                connect(f, c, 11)
                connect(f, e, 15)
                connect(c, e, 3)
    assert hsum == lsum and cross == 0
    trial = minimize(fixed, edges, sweeps)

    def read(p):
        return trial[site(p)] + p[axis] * (SHIFT // 2)

    regular = sum(w * (trial[x] - trial[y] - d) ** 2 for (x, y, d), w in edges.items())
    repeat = check_cross = 0
    for p in POINTS:
        c = node(p)
        for f, e in flags(c):
            x = read(f) - read(e)
            y = read(c) - read(e)
            if p in mask:
                assert x == y
                if site(e) not in alt:
                    assert x == 0
            elif site(e) in alt:
                check_cross += x * y
                repeat += 14 * y * y
            else:
                repeat += 26 * x * x - 22 * x * y + 14 * y * y
    assert repeat == regular and check_cross == 0
    denom = N**3 * SHIFT**2
    core = F(hsum, denom)
    assert G <= core < G + F(1, 10**12)
    return Potential(core, F(regular, 24 * denom))


if __name__ == "__main__":
    from edge_trial import rates

    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    eps = F(1, 1000)
    for r in range(3):
        q = potential(r)
        print(r, *map(float, q), float(q.normalized_upper(eps, rates(eps).primal)))
