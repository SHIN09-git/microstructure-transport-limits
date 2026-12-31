"""A four-way projection and pair-correlation ambiguity spanning all winding ranks."""

from itertools import product

from fibres import cells, index
from same_pairs import filled, members, observations
from voxel_data import DIRECTIONS

N = 12
POINTS = cells(N)
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
EXTRA = (
    ((0, 7, 7), (1, -1, -1)),
    ((0, 3, 0), (1, -1, 1)),
    ((0, 0, 3), (1, 1, -1)),
    ((0, 4, 7), (1, 1, -1)),
    ((0, 8, 11), (1, 1, -1)),
    ((0, 4, 0), (1, 1, 1)),
)
# Index by rank, from no face windings to all three axes.
RANK_ORDER = (2, 0, 3, 1)
ACTIVE = ((), (2,), (0, 2), (0, 1, 2))


def periodic_line(start, d, n=N):
    return {
        tuple((x + i * v) % n for x, v in zip(start, d, strict=True)) for i in range(n)
    }


def rank_family():
    base = filled(20)
    for p, d in EXTRA:
        assert d in DIRECTIONS
        line = periodic_line(p, d)
        assert len(line) == N
        addition = sum(1 << index(q, N) for q in line)
        assert all(not (a & addition) for a in base)
        base = [a | addition for a in base]
    return [base[i] for i in RANK_ORDER]


def high(a):
    return {POINTS[i] for i in members(a)}


def components(mask, degree=1, n=N):
    """Each component gives lifted coordinates of one spanning tree and all cycle labels."""
    moves = [
        d for d in product((-1, 0, 1), repeat=3) if 1 <= sum(map(abs, d)) <= degree
    ]
    unseen = set(mask)
    groups = []
    while unseen:
        root = min(unseen)
        tree = {root: root}
        unseen.remove(root)
        queue = [root]
        cycles = set()
        for p in queue:
            x, y, z = tree[p]
            for a, b, c in moves:
                t = (x + a, y + b, z + c)
                q = (t[0] % n, t[1] % n, t[2] % n)
                if q not in mask:
                    continue
                if q not in tree:
                    tree[q] = t
                    unseen.remove(q)
                    queue.append(q)
                elif t != tree[q]:
                    cycle = tuple((v - u) // n for v, u in zip(t, tree[q], strict=True))
                    cycles.add(cycle)
        groups.append((tree, cycles))
    return sorted(groups, key=lambda t: -len(t[0]))


def axial(groups, active):
    """No displacement in missing axes. One component spans the whole active lattice."""
    assert all(
        all(w[j] == 0 for j in range(3) if j not in active)
        for _, winds in groups
        for w in winds
    )
    # A pure axial winding may be a sum of two fundamental cycles.
    w = groups[0][1]
    sums = {
        tuple(x + y for x, y in zip(a, b, strict=True)) for a, b in product(w, repeat=2)
    }
    assert all(AXES[j] in (w | sums) for j in active)


def verify():
    rows = rank_family()
    assert all(a.bit_count() == 448 for a in rows)
    observations(N, rows)
    for rank, a in enumerate(rows):
        h = high(a)
        faces = components(h)
        edges = components(h, 2)
        low = components(set(POINTS) - h)
        axial(faces, ACTIVE[rank])
        axial(edges, range(3))
        axial(low, range(3))
        assert len(low) == 1 and len(low[0][0]) == 1280
        assert (len(faces), len(faces[0][0])) == [
            (32, 67),
            (19, 344),
            (20, 311),
            (28, 395),
        ][rank]
        assert (len(edges), len(edges[0][0])) == (8, 434)
        print(
            "rank",
            rank,
            "face components",
            len(faces),
            "largest",
            len(faces[0][0]),
            "axes",
            ACTIVE[rank],
        )
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
