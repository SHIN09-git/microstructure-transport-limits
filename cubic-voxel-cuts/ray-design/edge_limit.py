"""Leading square-root form on directions without high-phase face winding."""

from fractions import Fraction as F

from four_paths import ACTIVE, N, components, high, rank_family
from voxel_data import DIRECTIONS


def alternating(mask, n=N):
    """One unoriented link for each lattice edge with alternating phases."""
    for p in sorted(mask):
        for d in DIRECTIONS:
            if sum(map(abs, d)) != 2:
                continue
            q = tuple((s + t) % n for s, t in zip(p, d, strict=True))
            if q not in mask:
                continue
            middle = [
                tuple(q[i] if i == j else p[i] for i in range(3))
                for j in range(3)
                if d[j]
            ]
            if mask.isdisjoint(middle):
                yield p, q, d


def reduced(mask, axes):
    faces = components(mask)
    comp = {p: j for j, (tree, _) in enumerate(faces) for p in tree}
    loc = {p: t for tree, _ in faces for p, t in tree.items()}
    assert all(not v[i] for _, w in faces for v in w for i in axes)
    links = []
    for p, q, d in alternating(mask):
        step = [loc[p][i] + d[i] - loc[q][i] for i in axes]
        assert all(s % N == 0 for s in step)
        links.append((comp[p], comp[q], step))
    fixed = {comp[min(tree)] for tree, _ in components(mask, 2)}
    return len(faces), links, fixed


def solve(A, d):
    """Exact positive-definite system with d right hand sides."""
    m = len(A)
    r = [[F(x) for x in row] for row in A]
    for i in range(m):
        assert r[i][i] > 0
        v = r[i][i]
        r[i] = [x / v for x in r[i]]
        for j in range(m):
            if j == i or not r[j][i]:
                continue
            s = r[j][i]
            r[j] = [x - s * y for x, y in zip(r[j], r[i], strict=True)]
    return [row[m : m + d] for row in r]


def edge_solution(mask, axes):
    m, links, fixed = reduced(mask, axes)
    d = len(axes)
    A = [[0] * (m + d) for _ in range(m)]
    for i, j, delta in links:
        A[i][i] += 1
        A[j][j] += 1
        A[i][j] -= 1
        A[j][i] -= 1
        for k, u in enumerate(delta):
            A[i][m + k] += u
            A[j][m + k] -= u
    for i in fixed:
        A[i][i] += 1
    z = solve(A, d)
    assert all(not any(z[i]) for i in fixed)
    residual = [[0] * d for _ in range(m)]
    G = [[0] * d for _ in range(d)]
    for i, j, delta in links:
        jump = [z[j][k] - z[i][k] + delta[k] for k in range(d)]
        for k, x in enumerate(jump):
            residual[i][k] -= x
            residual[j][k] += x
            for l, y in enumerate(jump):
                G[k][l] += x * y / N**3
    assert all(not any(row) for row in residual)
    solve(G, 0)  # all positive pivots, no right hand sides
    return len(links), G, z


def energy(mask, axes):
    count, G, _ = edge_solution(mask, axes)
    return count, G


def check():
    for r, a in enumerate(rank_family()[:3]):
        axes = [i for i in range(3) if i not in ACTIVE[r]]
        m, G = energy(high(a), axes)
        print("rank", r, "axes", axes, "alternating edges", m)
        for row in G:
            print(
                " ".join(f"{float(x):.9f}" for x in row),
                " exact ",
                " ".join(map(str, row)),
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    check()
