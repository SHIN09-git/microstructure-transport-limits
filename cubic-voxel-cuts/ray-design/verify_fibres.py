"""Independent enumeration of integer quotients and compatible subset sizes."""

from collections import defaultdict
from functools import cache
from itertools import product
from math import comb

from fibres import census, invert, quotients, specimens, subsets
from voxel_data import DIRECTIONS, all_lines, small


def peel(m):
    """Peel by x+y+z. Re-evaluate each finished row by dot product."""
    cube = list(product(range(m), repeat=3))
    order = sorted(cube, key=sum)
    lookup = [order.index(p) for p in cube]
    rows = defaultdict(list)
    for j, (a, b, c) in enumerate(order):
        for (x, y, z), v in small().items():
            rows[x + a, y + b, z + c].append((j, v))
    tests = [set() for p in cube]
    for row in rows.values():
        j, sign = row[-1]
        tests[j].add(tuple((i, v * sign) for i, v in row[:-1]))
    assert all(tests)
    tests = [sorted(group, key=len) for group in tests]
    prefix = []

    def solve():
        j = len(prefix)
        if j == len(cube):
            q = tuple(prefix[i] for i in lookup)
            if any(q) and q > tuple(-a for a in q):
                yield q
            return
        bounds = set()
        for row in tests[j]:
            bounds.add(-sum(prefix[i] * v for i, v in row))
            if max(bounds) - min(bounds) > 2:
                return
        for t in range(max(bounds) - 1, min(bounds) + 2):
            prefix.append(t)
            yield from solve()
            prefix.pop()

    yield from solve()


def algebraic_counts(qs):
    """Nonzero positive quotient list. Link vertices by testing membership of differences."""
    available = set(qs)
    links = []
    for i, q in enumerate(qs):
        mask = 0
        for j in range(i + 1, len(qs)):
            if tuple(a - b for a, b in zip(qs[j], q, strict=True)) in available:
                mask |= 1 << j
        links.append(mask)

    @cache
    def polynomial(mask):
        if not mask:
            return (1,)
        out = [1]
        while mask:
            bit = mask & -mask
            mask -= bit
            child = polynomial(mask & links[bit.bit_length() - 1])
            for degree, x in enumerate(child, 1):
                if degree == len(out):
                    out.append(x)
                else:
                    out[degree] += x
        return tuple(out)

    return polynomial((1 << len(qs)) - 1)


def check(n):
    qs = sorted(peel(n - 9))
    assert qs == sorted(quotients(n - 9))
    if n == 11:
        p = list(product(range(2), repeat=3))
        expected = {(1,) * 8}
        for parity in [0, 1]:
            coords = [i for i, u in enumerate(p) if sum(u) % 2 == parity]
            for bits in range(1, 16):
                expected.add(
                    tuple(
                        int(any(i == j and bits >> k & 1 for k, j in enumerate(coords)))
                        for i in range(8)
                    )
                )
        assert set(qs) == expected

    coeffs = algebraic_counts(qs)
    hist, maxima = census(n)
    minvol = []
    for k, number in enumerate(coeffs, 1):
        assert sum(t for (j, _, _), t in hist.items() if j == k) == number
        a = min(y for j, _, y in hist if j == k)
        assert (k, a, a) in hist and min(x for j, x, _ in hist if j == k) == a
        minvol.append(a)
    assert max(k for k, _, _ in hist) == len(coeffs)
    assert len(maxima) == coeffs[-1]

    for pattern in maxima:
        base, *other = specimens(n, pattern)
        assert len(other) + 1 == len(coeffs) == len({base, *other})
        assert base.bit_count() == minvol[-1]
        for b in other:
            assert b.bit_count() == base.bit_count()
            diff = {}
            mask = base ^ b
            while mask:
                bit = mask & -mask
                mask -= bit
                i = bit.bit_length() - 1
                diff[i // (n * n), i // n % n, i % n] = 1 if bit & b else -1
            all_lines(diff, DIRECTIONS)
    for vol in set(minvol + [n**3 // 2]):
        counts = invert(subsets(n, hist, vol))
        assert sum(k * t for k, t in counts.items()) == comb(n**3, vol)
        assert max(k for k, t in counts.items() if t) == sum(a <= vol for a in minvol)
    print(
        "n",
        n,
        "differences",
        len(qs),
        "maximum",
        len(coeffs),
        "patterns",
        len(maxima),
        "minima",
        minvol,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    for n in range(10, 13):
        check(n)
