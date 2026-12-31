"""Finite reduction of all straight lines to rational boundary alignments."""

from itertools import combinations
from math import gcd


def grid(x, step, den):
    """An infinite crossing grid with origin x/den and spacing step/den."""
    x %= step
    g = gcd(x, step, den)
    return (x // g, step // g, den // g)


def knots(n, g):
    x, a, d = g
    return range(x, n * d + 1, a)


def anchored(n, points, den):
    """Rank two supplied by fixed grid crossings or by a spacing bound."""
    out = set()
    for x in points:
        for a in (1, n):
            out.add(grid(x, a * den, den))
    for x, y in combinations(sorted(points), 2):
        delta = y - x
        for k in range(1, delta // den + 1):
            out.add(grid(x * k, delta, den * k))
    return out


def double_contacts(n):
    """Neither family fixed on its own, but two distinct Y/Z coincidences."""
    out = set()

    def add(u, v):
        out.add((u, v) if u <= v else (v, u))

    for p in range(1, n + 1):
        for q in range(1, p + 1):
            if gcd(p, q) != 1:
                continue
            # Spacings p*h, q*h. One is fixed to an endpoint,
            # the other family has an integer knot.
            for a, b in ((p, q), (q, p)):
                for wall in (1, n):
                    den = a
                    h = wall
                    if min(p, q) * h < den or p * q * h > n * den:
                        continue
                    for i in range(n + 1):
                        x = i * den
                        for w in knots(n, (x % (b * h), b * h, den)):
                            if w + p * q * h <= n * den:
                                add(grid(w, p * h, den), grid(w, q * h, den))
            # Each family has an integer knot i or j. The first common
            # knot w equals i+r*p*h = j+s*q*h.
            for r in range(-n, n + 1):
                for s in range(-n, n + 1):
                    d = r * p - s * q
                    if d == 0:
                        continue
                    den = abs(d)
                    for k in range(1, n + 1):
                        if q * k < den or p * q * k > n * den:
                            continue
                        # i,j=i+sign(d)*k both in 0..n, and w in [0,n-p*q*h].
                        for i in range(
                            0 if d > 0 else k, n - k + 1 if d > 0 else n + 1
                        ):
                            w = i * den + r * p * k
                            if 0 <= w and w + p * q * k <= n * den:
                                add(grid(w, p * k, den), grid(w, q * k, den))
    return out


def vertices(n, verbose=False):
    """Cover the four-dimensional order-cell vertices up to transposition."""
    assert n >= 2
    first = anchored(n, range(n + 1), 1)
    result = set()
    for g in first:
        d = g[2]
        fixed = set(range(0, n * d + 1, d)) | set(knots(n, g))
        for k in anchored(n, fixed, d):
            result.add((g, k) if g <= k else (k, g))
    extra = double_contacts(n)
    if verbose:
        print(
            "grids, two-step pairs, two-contact pairs, additional pairs",
            len(first),
            len(result),
            len(extra),
            len(extra - result),
            flush=True,
        )
    result.update(extra)
    return sorted(result)
