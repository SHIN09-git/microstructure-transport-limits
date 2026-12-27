"""Finite 13-direction filter and cubic masking. Standard library only."""
from collections import Counter
from itertools import product, permutations
from math import gcd
from fractions import Fraction


def plus(p, q):
    return tuple(x+y for x, y in zip(p, q))


def scale(k, p):
    return tuple(k*x for x in p)


def cross(p, d):
    x, y, z = p
    u, v, w = d
    return (y*w-z*v, z*u-x*w, x*v-y*u)


DIRECTIONS = sorted((v for v in product((-1, 0, 1), repeat=3) if v > (0, 0, 0)),
                    key=lambda v: sum(map(abs, v)))


def small():
    # Coefficients of product_d (1-X^d), normalized to start at zero on each axis.
    a = {(0, 0, 0): 1}
    for d in DIRECTIONS:
        c = Counter(a)
        c.subtract({plus(p, d): v for p, v in a.items()})
        a = {p: v for p, v in c.items() if v}
    lower = tuple(map(min, zip(*a)))
    a = {plus(p, scale(-1, lower)): v for p, v in a.items()}
    assert tuple(map(max, zip(*a))) == (9, 9, 9)
    assert Counter(a.values()) == {1: 96, -1: 96}
    return a


def all_lines(a, directions):
    # No modulo here. Key p cross d labels the full straight line in space.
    for d in directions:
        lines = Counter()
        for p, v in a.items():
            lines[cross(p, d)] += v
        assert all(total == 0 for total in lines.values())


def orbit(p):
    for r in permutations(p):
        for sign in product((-1, 1), repeat=3):
            yield tuple(s*x for s, x in zip(sign, r))


def mask():
    # Before scaling by the base period. Small example, deliberately generous spacing.
    a = {}
    for p, v in small().items():
        for q in orbit(plus(p, (30, 60, 90))):
            assert q not in a
            a[q] = v
    assert len(a) == 192*48
    for (x, y, z), v in a.items():
        assert a[-x, y, z] == a[y, x, z] == a[y, z, x] == v
    all_lines(a, DIRECTIONS)
    return a


def verify_tag(a):
    # For each marked slot the unwrapped support stays in a single independent copy.
    lo, hi = min(a), max(a)
    delta = plus(hi, scale(-1, lo))
    assert [p for p in a if plus(p, delta) in a] == [lo]
    assert max(abs(i) for p in a for i in p) < 100
    print("Cubic support", len(a), "extreme offset", delta)
    # Input period and signed sums from the pinned, separately checked base arrays.
    rows = [(3, 6, 16), (4, 6, 16), (5, 42, -32), (6, 30, 128),
            (7, 30, 128), (8, 210, -256)]
    for order, L, diff in rows:
        P = 1280*L+1
        assert gcd(P, L) == 1
        for t in (0, 1):
            shift = plus((P//2,)*3, scale(t*L, delta))
            shifted = {tuple((L*x-y) % P for x, y in zip(p, shift)): v for p, v in a.items()}
            assert len(shifted) == len(a)
            assert all(4 < i < P-4 for p in shifted for i in p)
            # All shifts of points in one copy are a common translation.
            assert all(tuple((L*x-y) % P for x, y in zip(p, shift)) ==
                       plus(scale(L, p), tuple(P-y for y in shift)) for p in a)
        signed = sum(v**(order-1)*a.get(plus(p, delta), 0) for p, v in a.items())
        assert abs(signed) == 1
        gap = Fraction(signed*diff, (L*P)**3)
        assert gap
        print("order", order, "tag period", P, "tagged base side", L*P,
              "signed moment difference", gap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    assert len(DIRECTIONS) == 13
    a = small()
    all_lines(a, DIRECTIONS)
    assert all(sum(abs(d[i]) for d in DIRECTIONS) == 9 for i in range(3))
    print("10^3 filter: 96 positive and 96 negative, all 13 unwrapped line sums vanish.")
    verify_tag(mask())
