"""Maximum number of arrays with the 13 registered projections and periodic S2 fixed.

Proof by integer tests. No Fourier transforms in the example checks and no LP solver.
"""

import json
from functools import cache
from itertools import permutations, product
from pathlib import Path

from circles import candidates
from fibres import cells, index, patterns, quotients, specimens, supports, table
from voxel_data import DIRECTIONS, all_lines, small

HERE = Path(__file__).resolve().parent


def read_data(n):
    records = json.loads((HERE / "pair_bounds.json").read_text(encoding="ascii"))[
        str(n)
    ]
    for r in records:
        r["q"] = tuple(tuple(v) for v in r["q"])
    return records


def scatter(p, axes, flips, center):
    return tuple(
        p[j] if s == 1 else center[j] - p[j] for j, s in zip(axes, flips, strict=True)
    )


@cache
def maps():
    f = small()
    result = []
    for axes in permutations(range(3)):
        for flips in product((-1, 1), repeat=3):
            g = {scatter(p, axes, flips, (9,) * 3): v for p, v in f.items()}
            sign = g[min(f)] * f[min(f)]
            assert g == {p: sign * v for p, v in f.items()}
            result.append((axes, flips, sign))
    return result


def limits(points):
    return tuple(
        zip(*[(min(a), max(a)) for a in zip(*points, strict=True)], strict=True)
    )


def canonical(family, m):
    """Remove translations, signed axis permutations, and choice of base."""
    pts = cells(m)
    support = [p for j, p in enumerate(pts) if any(q[j] for q in family)]
    low, high = limits(support)
    center = tuple(b - a for a, b in zip(low, high, strict=True))
    keys = [
        (index(p, m), tuple(t - u for t, u in zip(p, low, strict=True)))
        for p in support
    ]
    options = []
    for axes, flips, sgn in maps():
        pairs = [(i, index(scatter(p, axes, flips, center), m)) for i, p in keys]
        arrays = []
        for q in family:
            v = [0] * len(q)
            for i, j in pairs:
                v[j] = sgn * q[i]
            arrays.append(tuple(v))
        arrays.sort()
        options.append(
            tuple(
                tuple(x - y for x, y in zip(q, arrays[0], strict=True)) for q in arrays
            )
        )
    return min(options)


def classes(n):
    if n == 12:
        valid = candidates()
    else:
        assert n == 11
        qs = sorted(quotients(2))
        cols = table(2)
        valid = [
            ((0,) * 8, qs[i], qs[j])
            for group, _, _ in patterns([supports(q, cols) for q in qs])
            if len(group) == 2
            for i, j in [group]
        ]
        assert len(valid) == 102
    return {canonical(t, n - 9) for t in valid}


def members(x):
    while x:
        bit = x & -x
        yield bit.bit_length() - 1
        x -= bit


def automorphisms(n, arr):
    """Permutations that actually preserve the set of partial specimens."""
    pts = cells(n)
    base = [frozenset(members(row)) for row in arr]
    used = frozenset.union(*base)
    low, high = limits([pts[i] for i in used])
    groups = []
    for axes, flips, _ in maps():
        if any(high[i] - low[i] != high[j] - low[j] for i, j in enumerate(axes)):
            continue
        center = [u + v for u, v in zip(low, high, strict=True)]
        delta = [low[i] - low[j] for i, j in enumerate(axes)]

        def move(p, axes=axes, flips=flips, center=center, delta=delta):
            dest = scatter(p, axes, flips, center)
            return index(
                tuple((a + b) % n for a, b in zip(dest, delta, strict=True)), n
            )

        perm = [move(p) for p in pts]
        if all(frozenset(perm[i] for i in row) in base for row in base):
            assert len(set(perm)) == n**3
            groups.append(perm)
    return groups


def orbits(n, arr):
    groups = automorphisms(n, arr)
    used = set().union(*(members(row) for row in arr))
    free = set(range(n**3)) - used
    while free:
        i = min(free)
        group = {p[i] for p in groups}
        assert i in group and group <= free
        free -= group
        yield group


def shifted(n, pts, t):
    a, b, c = pts[t]
    return [((x + a) % n * n + (y + b) % n) * n + (z + c) % n for x, y, z in pts]


def linear_bound(n, rec):
    """Weighted combination of autocorrelation equations on orbit-averaged fills."""
    qs = rec["q"]
    arr = specimens(n, qs[1:])
    D = rec["price"]
    assert type(D) is int and D >= 0
    rows = [[row >> i & 1 for i in range(n**3)] for row in arr]
    rhs = 0
    coeff = [0] * (n**3)
    pts = cells(n)
    for j, t, w in rec["terms"]:
        assert 0 < j < len(arr) and 0 <= t < n**3 and type(w) is int
        a, b = rows[0], rows[j]
        for p, r in enumerate(shifted(n, pts, t)):
            rhs += w * (a[p] * a[r] - b[p] * b[r])
            coeff[p] += w * (b[r] - a[r])
            coeff[r] += w * (b[p] - a[p])
    bound = rhs + D * arr[0].bit_count()
    for orb in orbits(n, arr):
        bound += min(0, len(orb) * D - sum(coeff[p] for p in orb))
    if D == 0:
        assert bound > 0
        return None
    return (bound + D - 1) // D


def filled(i, path=None):
    n = 12
    if path is None:
        path = HERE / f"fill-{i}.mask"
    rows = path.read_text(encoding="ascii").splitlines()
    assert len(rows) == 144 and all(len(s) == 12 and set(s) <= {"0", "1"} for s in rows)
    fill = int("".join(rows)[::-1], 2)
    return specimens(n, read_data(n)[i]["q"][1:], fill)


def observations(n, arrays):
    """Finite line sums and all ordered cyclic differences, using integers."""
    pts = cells(n)
    assert len(set(arrays)) == len(arrays)
    assert all(a.bit_count() == arrays[0].bit_count() for a in arrays)
    original = None
    for a in arrays:
        diff = {pts[i]: 1 if a >> i & 1 else -1 for i in members(arrays[0] ^ a)}
        all_lines(diff, DIRECTIONS)
        occupied = [pts[i] for i in members(a)]
        pairs = [0] * (n**3)
        for x, y, z in occupied:
            for u, v, w in occupied:
                pairs[(((x - u) % n) * n + (y - v) % n) * n + (z - w) % n] += 1
        if original is None:
            original = pairs
        assert pairs == original


def verify():
    for n in (11, 12):
        reduced = classes(n)
        records = read_data(n)
        assert reduced == {rec["q"] for rec in records}
        assert len(reduced) == len(records)
        possible = {
            i: b
            for i, rec in enumerate(records)
            if (b := linear_bound(n, rec)) is not None
        }
        print(n, len(reduced), "types. Lower bounds on surviving types", possible)
        if n == 11:
            assert possible == {}
        else:
            assert set(possible) == {1, 2, 5, 20}
            assert min(possible.values()) >= 360

    for n in (10, 11):
        f = small()
        twins = [sum(1 << index(p, n) for p, v in f.items() if v == s) for s in [1, -1]]
        observations(n, twins)
    for i, w in [(1, 504), (20, 376)]:
        arr = filled(i)
        assert len(arr) == 4 and arr[0].bit_count() == w
        observations(12, arr)
        print("n=12 type", i, "four samples of volume", w)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
