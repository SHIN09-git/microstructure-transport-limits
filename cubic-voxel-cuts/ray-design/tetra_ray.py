"""A globally optimal chord for the tetrahedral triplet class, including W73."""

from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import permutations, product
from math import sqrt

from four_paths import high
from grid_contacts import vertices
from local_windows import pair
from optimal_ray import solve
from spot import Ray, total, weights
from triple import layout
from verify_contacts import audit, direct_cover

RAY = Ray(F(1, 3), F(1, 3), F(1), F(0))


def difference():
    a, b = map(high, layout()[:2])
    return {p: 1 if p in a else -1 for p in a | b}


def optimize(full=False):
    f = difference()
    images = set()
    for perm in permutations(range(3)):
        for flips in product((0, 1), repeat=3):

            def move(p, L, perm=perm, flips=flips):
                return tuple(
                    L - p[i] if j else p[i] for i, j in zip(perm, flips, strict=True)
                )

            assert {v * f.get(move(p, 11), 0) for p, v in f.items()} in ({1}, {-1})
            images.add(tuple(sorted((move((0, 1, 0), 12), move((12, 5, 4), 12)))))
    assert len(images) == 48
    grids = vertices(12)
    assert len(grids) == 45821
    best, holders = solve(12, f, grids)
    g = (0, 3, 1)
    assert best == F(539, 9)
    assert holders == [
        (g, g, 0, 1, -7),
        (g, g, 1, 0, 7),
        (g, g, 7, 8, -7),
        (g, g, 8, 7, 7),
    ]
    print(
        len(grids),
        "grid pairs, best squared gap",
        best,
        sqrt(best),
        len(images),
        "lines",
    )
    if full:
        assert direct_cover(12) == set(grids)
        n = audit(12, f, grids)
        assert n == 45821 * 625 == 28638125
        print(n, "independent signed sums")


def extrema(d):
    assert 0 <= d <= F(1, 2)
    nodes = {-d, F(0), d}
    if d >= F(1, 3):
        nodes.update((F(-1, 3), F(1, 3)))
    a, b = map(high, pair())
    change = high(layout()[0])
    rows = [weights(RAY, 12, x, y) for x, y in product(nodes, repeat=2)]
    return (
        min(total(w, a) for w in rows),
        max(total(w, b) for w in rows),
        min(total(w, a) - total(w, b) for w in rows),
        min(total(w, change) for w in rows),
        max(sum(w.values()) - total(w, change) for w in rows),
    )


def interval(d):
    """Minimum W73 rank-zero signal and maximum rank-three signal, in x units."""
    d = F(d)
    if not 0 <= d <= F(1, 2):
        raise ValueError("offset must be between 0 and 1/2")
    return 8 - 6 * d, 1 + 9 * d + max(0, 6 * d - 2)


def check():
    for d in map(F, ("0", "1/6", "1/3", "5/12", "1/2", "3/7", "2/5", "1/12")):
        a, b, g, u, v = extrema(d)
        assert (a, b) == interval(d) and a - b == g
        if d <= F(1, 3):
            assert (u, v) == (7 - 12 * d, 5 + 12 * d)
    assert interval(F(3, 7)) == (F(38, 7),) * 2
    assert interval(F(2, 5)) == (F("5.6"), 5)
    assert RAY.speed2 == F(11, 9)
    print("W73 first loss of guaranteed spacing at 3/7; 2/5 gap squared", F(11, 25))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    check()
    optimize(args.full)
