"""Sharp volume thresholds for finite homometry at side 11. Integer checks only."""

import json
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

from fibres import cells, index, quotients
from finite_pairs import CENTERS, POINTS, build, instance, profiles, shifts

CERT = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="ascii"))


def catalog():
    corners = cells(2)
    allowed = {tuple([1] * 8)}
    for parity in (0, 1):
        part = [p for p in corners if sum(p) % 2 == parity]
        for k in range(1, 5):
            for sub in combinations(part, k):
                allowed.add(tuple(int(p in sub) for p in corners))
    assert set(quotients(2)) == allowed and len(allowed) == 31


def rows(size):
    """Row t is (incidences, lower, upper) for the convolution Q Z at t."""
    plus, minus = build(size, [0] * 500)
    table = [[] for _ in POINTS]
    for i, p in enumerate(CENTERS):
        for d in shifts(size):
            t = tuple(x + y for x, y in zip(p, d, strict=True))
            table[index(t, 11)].append(min(i, 999 - i))
    return [
        (tuple(sorted(row)), -int(t in plus and t in minus), int(t not in plus | minus))
        for t, row in zip(POINTS, table, strict=True)
    ]


def terms(table, data):
    """Signed row combination, taking the endpoint giving an upper bound."""
    for i, w in data:
        assert type(w) is int and 0 <= i < len(table)
        row, l, h = table[i]
        yield row, w, w * (h if w > 0 else l)


def triangle():
    table = rows(3)
    coeff = [0] * 500
    rhs = 0
    for row, w, b in terms(table, CERT["triangle"]):
        rhs += b
        for j in row:
            coeff[j] += w
    assert coeff == [-2] * 500 and rhs == 13
    return -(rhs // 2)


def symmetries(table):
    """The signed permutations preserve the whole system of constraints."""
    original = Counter(table)
    for axes in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            g = []
            for p in CENTERS[:500]:
                i = index(
                    tuple(
                        p[j] if s == 1 else 9 - p[j]
                        for j, s in zip(axes, signs, strict=True)
                    ),
                    10,
                )
                g.append(min(i, 999 - i))
            assert sorted(g) == list(range(500))
            assert (
                Counter((tuple(sorted(g[k] for k in row)), a, b) for row, a, b in table)
                == original
            )
            yield g


def key(group):
    return [min(t) for t in zip(*group, strict=True)]


def tetrahedron():
    table = rows(4)
    group = list(symmetries(table))
    # X = E[Z] after a uniformly random group action.
    labels = key(group)
    d = CERT["scale"]
    assert type(d) is int and d > 0
    coeff = Counter()
    rhs = 0
    for item in CERT["tetrahedron"]:
        p = item["p"]
        assert 0 <= p < 500
        # Y = E[Z * 1{Z_p <= -1}], m = Pr{Z_p <= -1}
        sub = key([g for g in group if g[p] == p])
        cond = Counter()
        mass = 0
        for row, w, b in terms(table, item["negative"]):
            for j in row:
                cond[sub[j]] += w
            mass -= b
        for row, w, b in terms(table, item["other"]):
            for j in row:
                coeff[labels[j]] += w
                cond[sub[j]] -= w
            mass += b
            rhs += b
        # Both Y_p + m and Y_p - X_p are nonpositive by integrality.
        a, b = item["split"]
        assert type(a) is int and type(b) is int and min(a, b) >= 0
        cond[sub[p]] += a + b
        mass += a
        coeff[labels[p]] -= b
        assert mass == 0 and not any(cond.values())
    assert coeff == Counter({i: -d * k for i, k in Counter(labels).items()})
    assert 12 * d < rhs < 13 * d
    return -(rhs // d)


def verify():
    catalog()
    for size, fn, expected in [(3, triangle, 252), (4, tetrahedron, 288)]:
        lower = fn()
        assert size * (96 + 2 * lower) == expected
        pair = instance(expected)
        assert all(len(a) == expected for a in pair)
        a, b = profiles(pair)
        assert a[0] != b[0]
        print(size, "sum of corrections >=", lower, "minimum volume", expected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
