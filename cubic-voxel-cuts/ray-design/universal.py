"""One nonadaptive extra ray for all side-11 or side-12 projection data."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm, sqrt

from fibres import index, quotients, supports, table
from spot import Ray, weights

ALT12 = Ray(F(21, 40), F(21, 50), F(61, 40), F(314, 50))
R11 = Ray(F(2, 9), F(2, 9), F(25, 9), F(52, 9))
R12 = Ray(F(22, 36), F(22, 42), F(187, 36), F(197, 42))


def gaps(n, ray):
    """Independent contractions by associating the shift sum in the two orders."""
    w = {index(p, n): v for p, v in weights(ray, n).items()}
    cols = table(n - 9)
    signal = [sum(a * w.get(i, 0) for i, a in col) for col in cols]
    hist = Counter()
    for q in quotients(n - 9):
        pos, neg = supports(q, cols)
        g = sum(t * z for t, z in zip(q, signal, strict=True))
        direct = sum(v * ((pos >> i & 1) - (neg >> i & 1)) for i, v in w.items())
        assert direct == g and g
        hist[abs(g)] += 1
    return signal, hist


def first_change(n, ray):
    """Radius before two initially distinct crossing positions can exchange order."""
    p, q, b, c = ray
    events = [(F(i), 0, 0) for i in range(n + 1)]
    events.extend(((j - b) / p, -1 / p, 0) for j in range(n + 1))
    events.extend(((k - c) / q, 0, -1 / q) for k in range(n + 1))
    distances = []
    for (x, i, j), (y, k, l) in combinations(events, 2):
        if (i, j) == (k, l):
            continue
        if x == y:
            # Only the axes and the main diagonal may subdivide the offset square.
            assert i == k or j == l or i - k == l - j
        else:
            distances.append(abs(x - y) / (abs(i - k) + abs(j - l)))
    return min(distances)


def tolerance(n, ray):
    """First possible tie. Also return two affine margins valid up to their zeros."""
    d = first_change(n, ray)
    offsets = list(product([-d, F(0), d], repeat=2))
    w = [
        {index(pt, n): v for pt, v in weights(ray, n, s, t).items()} for s, t in offsets
    ]
    den = lcm(*(value.denominator for row in w for value in row.values()))
    w = [{i: int(den * v) for i, v in row.items()} for row in w]

    def total(mask):
        return [sum(v for i, v in row.items() if mask >> i & 1) for row in w]

    cols = table(n - 9)
    paths = []
    for q in quotients(n - 9):
        p, m = supports(q, cols)
        pos, neg = total(p), total(m)
        if pos[4] < neg[4]:
            pos, neg = neg, pos
        base = pos[4] - neg[4]
        assert base > 0
        same = min(a - b for a, b in zip(pos, neg, strict=True))
        common_sites = [
            [(k, v) for k, v in row.items() if not ((p | m) >> k & 1)] for row in w
        ]
        unknown = min(
            pos[i]
            - neg[j]
            - sum(max(0, v - w[i].get(k, 0)) for k, v in common_sites[j])
            for i, j in product(range(9), repeat=2)
        )
        paths.append((base, same, unknown))
    nominal = F(min(x for x, _, _ in paths), den)
    roots = []
    for i in (1, 2):
        first = min(d * row[0] / (row[0] - row[i]) for row in paths if row[i] < row[0])
        assert first <= d
        # A single active affine segment may (but need not) span the full interval.
        direct = any(
            F(row[0], den) == nominal and d * row[0] == first * (row[0] - row[i])
            for row in paths
        )
        roots.append((first, direct))
    return d, roots


def verify():
    for n, ray in [(11, R11), (12, R12), (12, ALT12)]:
        signal, hist = gaps(n, ray)
        d = min(hist)
        print(
            "n",
            n,
            hist.total(),
            "differences",
            hist[d],
            "at minimum",
            d,
            "axial, Euclidean",
            float(d) * sqrt(ray.speed2),
        )
        if n == 11:
            assert signal == [1, -5, 1, 1] * 2
            assert hist == {1: 6, 2: 8, 3: 8, 4: 7, 5: 2}
        else:
            assert (
                d == F(1, 22 if ray == R12 else 21)
                and hist.total() == 1223
                and hist[d] == 22
            )
        limit, roots = tolerance(n, ray)
        print("offsets", limit, *roots)
        assert all(direct for _, direct in roots)
        assert [v[0] for v in roots] == {
            R11: [F(1, 9), F(2, 63)],
            R12: [F(1, 354), F(1, 894)],
            ALT12: [F(1, 210), F(1, 850)],
        }[ray]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
