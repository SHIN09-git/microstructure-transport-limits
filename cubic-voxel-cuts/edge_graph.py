"""Compute the sqrt(eta) coefficient by exact graph reduction when K(0)=0."""

from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter


def cell_law(n, high, direction=(1, 0, 0)):
    """Return None when a face winding makes K(0)>0; else an exact fraction."""
    sites = list(product(range(n), repeat=3))
    assert n >= 1 and high <= set(sites)

    def move(p, i, s=1):
        q = list(p)
        q[i] = (q[i] + s) % n
        return tuple(q)

    # Write total potential at p as e.p + offset[p] + t[component[p]].
    ids, off = {}, {}
    count = 0
    for p in sites:
        if p not in high or p in ids:
            continue
        count += 1
        ids[p], off[p] = count, 0
        queue = [p]
        for q in queue:
            for i in range(3):
                for s in (-1, 1):
                    r = move(q, i, s)
                    if r not in high:
                        continue
                    val = off[q] - s * direction[i]
                    if r in off:
                        if off[r] != val:
                            return None
                    else:
                        ids[r], off[r] = count, val
                        queue.append(r)

    # Keep self-loops, parallel edges and physical displacements across a seam.
    edges = []
    for p in sites:
        for i, j in combinations(range(3), 2):
            q, r = move(p, i), move(p, j)
            s = move(q, j)
            pat = (p in high, q in high, r in high, s in high)
            if pat == (True, False, False, True):
                x, y, g = p, s, direction[i] + direction[j]
            elif pat == (False, True, True, False):
                x, y, g = q, r, direction[j] - direction[i]
            else:
                continue
            edges.append((ids[x], ids[y], g + off[y] - off[x]))
    return minimum(edges) / n**3


def minimum(edges):
    adj = {}
    for x, y, g in edges:
        adj.setdefault(x, set()).add(y)
        adj.setdefault(y, set()).add(x)
    seen = set()
    free = {}
    for x in sorted(adj):
        if x in seen:
            continue
        seen.add(x)
        queue = [x]
        for z in queue:
            for v in sorted(adj[z] - seen):
                free[v] = len(free)
                seen.add(v)
                queue.append(v)
    n = len(free)
    M = [[F(0)] * (n + 1) for _ in range(n)]
    for x, y, g in edges:
        for u, v, b in [(x, y, g), (y, x, -g)]:
            if u not in free:
                continue
            row = M[free[u]]
            row[free[u]] += 1
            row[-1] += b
            if v in free:
                row[free[v]] -= 1
    for i in range(n):
        assert M[i][i] > 0
        row = M[i] = [v / M[i][i] for v in M[i]]
        for j in range(n):
            if i != j and M[j][i]:
                M[j] = [v - M[j][i] * w for v, w in zip(M[j], row)]
    z = {u: (M[free[u]][-1] if u in free else F(0)) for u in adj}
    grad = dict.fromkeys(z, F(0))
    total = F(0)
    for x, y, g in edges:
        drop = z[y] - z[x] + g
        total += drop**2
        grad[x] -= drop
        grad[y] += drop
    assert not any(grad.values())
    return total


def run():
    sites = list(product(range(2), repeat=3))
    chess = {q for q in sites if sum(q) % 2 == 0}
    column = {q for q in sites if (q[0] + q[1]) % 2 == 0}
    tips = {(0, 0, 0), (1, 1, 1)}
    assert cell_law(2, chess) == 2
    assert cell_law(2, chess, (1, 2, 3)) == 28
    assert cell_law(2, column) == 1
    assert cell_law(2, column, (0, 0, 1)) is None
    assert cell_law(2, tips) == 0
    assert cell_law(2, set(sites)) is None
    counts = Counter()
    for m in range(256):
        high = {q for k, q in enumerate(sites) if (m >> k) & 1}
        counts[cell_law(2, high)] += 1
    assert counts == {0: 35, None: 175, F(1, 2): 24, 1: 20, 2: 2}
    for c, n in counts.items():
        print(c, n)
    from check10 import material

    for tag in ("iso10",):
        a, b = material(tag)
        assert cell_law(10, a) is None
        assert cell_law(10, b) == 0
        assert cell_law(10, set(product(range(10), repeat=3)) - a) is None
        assert cell_law(10, set(product(range(10), repeat=3)) - b) is None
    print("iso10 face and edge winding checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    run()
