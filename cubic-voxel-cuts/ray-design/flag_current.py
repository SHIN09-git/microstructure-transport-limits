"""Integer flux certificates for the 448-voxel quartet.

The scalar graph solves only choose trial fields. The equalities below, not
the precision or optimality of the graph solves, certify current conservation.
"""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import lcm
from typing import NamedTuple

from edge_limit import alternating, solve
from four_paths import AXES, N, high, rank_family


class Link(NamedTuple):
    p: tuple
    q: tuple
    delta: tuple
    edge: bool


def links(mask, include_edges=True, n=N):
    for p in sorted(mask):
        for d in AXES:
            q = tuple((a + b) % n for a, b in zip(p, d, strict=True))
            if q in mask:
                yield Link(p, q, d, False)
    if include_edges:
        for p, q, d in alternating(mask, n):
            yield Link(p, q, d, True)


def step(d, axis):
    """Component indexed by 0,1,2 or dot product with an integral loading."""
    if isinstance(axis, int):
        return d[axis]
    assert all(type(b) is int for b in axis)
    return sum(a * b for a, b in zip(d, axis, strict=True))


def trial(mask, arcs, axis, weight, scale):
    """Weighted graph elimination and integer rounding, followed by a tree correction."""
    adj = {p: {} for p in mask}
    rhs = defaultdict(float)
    for p, q, d, edge in arcs:
        w = weight if edge else 1.0
        adj[p][q] = adj[q][p] = w
        rhs[p] += step(d, axis) * w
        rhs[q] -= step(d, axis) * w

    steps = []
    while adj:
        p = min(adj, key=lambda t: (len(adj[t]), t))
        row = adj.pop(p)
        z = sum(row.values())
        steps.append((p, row, z, rhs[p]))
        for q, w in row.items():
            del adj[q][p]
            rhs[q] += w * rhs[p] / z
        for (u, x), (v, y) in combinations(row.items(), 2):
            adj[u][v] = adj[v][u] = adj[u].get(v, 0) + x * y / z
    potentials = {}
    for p, row, z, b in reversed(steps):
        potentials[p] = (
            (b + sum(w * potentials[q] for q, w in row.items())) / z if z else 0.0
        )
    current = []
    imbalance = defaultdict(int)
    graph = defaultdict(list)
    for i, (p, q, d, edge) in enumerate(arcs):
        w = weight if edge else 1.0
        val = round(scale * w * (step(d, axis) + potentials[q] - potentials[p]))
        current.append(val)
        imbalance[p] += val
        imbalance[q] -= val
        graph[p].append((q, i, 1))
        graph[q].append((p, i, -1))

    seen = set()
    for root in sorted(mask):
        if root in seen:
            continue
        seen.add(root)
        queue = [root]
        correction = []
        for p in queue:
            for q, i, s in graph[p]:
                if q not in seen:
                    seen.add(q)
                    queue.append(q)
                    correction.append((p, q, i, s))
        for p, q, i, s in reversed(correction):
            current[i] += s * imbalance[q]
            imbalance[p] += imbalance[q]
            imbalance[q] = 0
        assert imbalance[root] == 0
    return current


def loads(mask, arcs, current):
    """Outgoing flux per face or alternating edge, labelled by the incident faces."""
    faces = {p: [0] * 6 for p in mask}
    edge = {p: defaultdict(int) for p in mask}
    for (p, q, d, is_edge), j in zip(arcs, current, strict=True):
        assert type(j) is int
        for cell, s in ((p, 1), (q, -1)):
            ids = tuple(2 * k + int(s * x > 0) for k, x in enumerate(d) if x)
            if is_edge:
                assert len(ids) == 2
                edge[cell][ids] = s * j
            else:
                assert len(ids) == 1
                faces[cell][ids[0]] = s * j
    for p in mask:
        assert sum(faces[p]) + sum(edge[p].values()) == 0
        assert all(not faces[p][u] and not faces[p][v] for u, v in edge[p])
    return faces, edge


def face(v, k):
    return 2 * k + ((v >> k) & 1)


@cache
def local():
    """Undirected graph of 24 face quadrants inside one high cube."""
    nb = [[] for _ in range(24)]
    for v in range(8):
        for k in range(3):
            for j in range(3):
                if j == k:
                    continue
                i = 3 - j - k
                # s=L neighbour, t=1 neighbour, incident faces, second flag on the quadrant
                nb[3 * v + k].append(
                    (
                        3 * (v ^ (1 << i)) + k,
                        3 * v + j,
                        face(v, k),
                        face(v, j),
                        face(v, i),
                    )
                )
    A = [[0] * 48 for _ in range(24)]
    for i, row in enumerate(nb):
        A[i][i] = 4
        A[i][24 + i] = 1
        for s, t, *_ in row:
            A[i][s] -= 1
            A[i][t] -= 1
    A[0][0] += 1
    inv = solve(A, 24)
    factor = lcm(*(x.denominator for row in inv for x in row))
    return nb, factor, [[int(factor * x) for x in row] for row in inv]


def cell_energy(J, S):
    """Regular current is constant on each of 48 flags. Work in units 1/(2*factor)."""
    if not any(J) and not any(S.values()):
        return 0
    nb, factor, inv = local()
    scale = 2 * factor
    target = [0] * 24
    for i, row in enumerate(nb):
        for _, _, f, g, _ in row:
            sigma = S.get((min(f, g), max(f, g)), 0)
            target[i] += J[f] + J[g] + 4 * sigma
    assert sum(target) == 0
    u = [sum(a * b for a, b in zip(row, target, strict=True)) for row in inv]
    out = 0
    flags = {}
    for i, row in enumerate(nb):
        for s, t, f, g, h in row:
            sigma = scale * S.get((min(f, g), max(f, g)), 0)
            x = u[s] - u[i]
            y = u[i] - u[t] - factor * (J[f] + J[g])
            z = -scale * J[f]
            # Total outward currents on each internal face, in units scale/8.
            flags[i, g] = (x, z - y, y - x - 2 * sigma, y, z)
            out += x * x + y * y + z * z
    for i, row in enumerate(nb):
        for s, t, f, g, h in row:
            a, b, c, y, z = flags[i, g]
            assert a + flags[s, g][0] == 0
            assert b + flags[t, f][1] == 0
            assert c + flags[i, h][2] == 0
            if S.get((min(f, g), max(f, g)), 0):
                assert not z and y + flags[t, f][3] == 0
    return out


class Flux(NamedTuple):
    work2: F
    regular: F
    core: F

    def normalized_lower(self, eps, dual):
        # Lower bound on K/eps for 0<eps=sqrt(eta).
        return self.work2 / (eps * self.regular + dual * self.core)


def flux(rank, axis=1, weight=0.001, scale=1 << 35):
    mask = high(rank_family()[rank])
    arcs = list(links(mask, weight > 0))
    current = trial(mask, arcs, axis, weight, scale)
    return assess(mask, arcs, current, axis, scale)


def assess(mask, arcs, current, axis, scale, n=N):
    faces, edge = loads(mask, arcs, current)
    vol = n**3
    power = sum(
        j * step(d, axis) for (_, _, d, _), j in zip(arcs, current, strict=True)
    )
    W2 = F(power, vol * scale) ** 2
    R = sum(cell_energy(faces[p], edge[p]) for p in mask)
    denom = 48 * (2 * local()[1] * scale) ** 2 * vol
    C = sum(j * j for a, j in zip(arcs, current, strict=True) if a.edge)
    return Flux(W2, F(R, denom), F(C, vol * scale**2))


if __name__ == "__main__":
    from edge_trial import rates

    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    e = F(1, 1000)
    for rank in range(4):
        q = flux(rank, weight=0 if rank == 3 else float(e))
        print(rank, [float(x) for x in q], float(q.normalized_lower(e, rates(e).dual)))
