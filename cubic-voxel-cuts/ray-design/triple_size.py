"""Exact size and translation census for 13 views plus periodic triples at n=12.

No rotational or volume assumption. Quotients are oriented by their first
nonzero entry. T_t f(p) = f(p+t), so g = T_t f - f is integrated forward.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb

from circles import active, collinear, dot, values
from fibres import quotients, supports, table
from fourth import GROUP, Relations, minus, neg
from same_pairs import observations, shifted
from short_three import integrate

ZERO = (0,) * 27
CELLS = range(1728)


def spectral_types():
    words = list(quotients(3))
    taps = [[(i, a) for i, a in enumerate(q) if a] for q in words]
    freq = [set() for _ in words]
    for k in active():
        for s, v in zip(freq, values(taps, k), strict=True):
            if v is not None:
                s.update((k, neg(k)))
    by = defaultdict(list)
    for q, s in zip(words, freq, strict=True):
        by[frozenset(s)].append(q)
    assert len(words) == 1223 and len(by) == 257
    return by


def exceptions(by):
    """If S-S plus S is the whole group, the phase on S fixes all ratios."""
    complete = []
    rare = {}
    for s in sorted(by, key=lambda v: (len(v), sorted(v))):
        if any(t <= s for t in complete):
            continue
        rel = Relations(s)
        rel.use_triples(s)
        if rel.index() == 1728 and len(s | {minus(x, y) for x in s for y in s}) == 1728:
            complete.append(s)
        else:
            for q in by[s]:
                rare[q] = len(s)
    assert len(rare) == 19
    assert Counter(rare.values()) == {200: 12, 288: 1, 312: 1, 336: 1, 384: 4}
    print(
        "remaining oriented differences without a translation proof",
        Counter(rare.values()),
    )
    return rare


@cache
def cycles(t):
    perm = shifted(12, GROUP, GROUP.index(t))
    seen = set()
    result = []
    for i in CELLS:
        if i in seen:
            continue
        p = i
        path = []
        while p not in seen:
            seen.add(p)
            path.append(p)
            p = perm[p]
        assert p == i
        result.append(path)
    assert len({len(c) for c in result}) == 1
    return result


def subtract(a, b):
    return tuple(i - j for i, j in zip(a, b, strict=True))


def positive(q):
    assert q != ZERO
    return q if q > ZERO else subtract(ZERO, q)


@cache
def delta(q):
    x, y = supports(q, table(3))
    return [(x >> i & 1) - (y >> i & 1) for i in CELLS]


def translations(by):
    # The annihilator of each support is trivial: a pair has at most one shift.
    free = {k: frozenset(t for t in GROUP if dot(k, t) % 12) for k in active()}
    keys = set(free)
    feasible = {}
    hist = Counter()
    for s, qs in by.items():
        columns = [free[k] for k in s & keys]
        assert len(columns) * 2 == len(s)
        assert len(frozenset.union(*columns)) == 1727
        moves = sorted(frozenset.intersection(*columns))
        for q in qs:
            g = delta(q)
            solutions = {}
            for t in moves:
                data = integrate(g, cycles(t))
                if data is not None:
                    fixed, empty = data
                    period = len(cycles(t)[0])
                    solutions[t] = (fixed, empty, period)
                    hist[fixed, empty, period] += 1
            if solutions:
                feasible[q] = solutions
    assert len(feasible) == 59 and hist == {
        (144, 720, 2): 1,
        (312, 276, 4): 8,
        (432, 144, 6): 16,
        (438, 142, 6): 16,
        (468, 132, 6): 32,
        (474, 130, 6): 16,
        (504, 120, 6): 12,
        (552, 104, 6): 8,
        (576, 96, 6): 6,
        (468, 66, 12): 144,
    }
    pairs = Counter()
    for (v, r, l), n in hist.items():
        for k in range(r + 1):
            pairs[v + k * l] += n * comb(r, k)
    assert all(pairs[v] == pairs[1728 - v] for v in pairs)
    print("translation stencils", len(feasible), "(stencil,shift) counts", hist)
    return feasible, pairs


def construct(d, t, e=None):
    """One A with T_t A - A=d and A+e binary. Record all still free cycles."""
    fixed = 0
    free = []
    for path in cycles(t):
        choices = []
        for start in (0, 1):
            row = 0
            b = start
            for i in path:
                if b not in (0, 1) or (e is not None and b + e[i] not in (0, 1)):
                    break
                row |= b << i
                b += d[i]
            else:
                if b == start:
                    choices.append(row)
        if not choices:
            return None
        if len(choices) == 2:
            assert not choices[0] and choices[1].bit_count() == len(path)
            free.append(choices[1])
        else:
            fixed |= choices[0]
    return fixed, free


def surviving(rare, feasible):
    pool = sorted(rare.keys() | feasible.keys())
    assert len(pool) == 74
    taps = [[(i, a) for i, a in enumerate(q) if a] for q in pool]
    points = [dict(zip(pool, values(taps, t), strict=True)) for t in active()]
    edges = circles = 0
    selected = {}
    for a, b in combinations(pool, 2):
        if subtract(b, a) not in pool:
            continue
        edges += 1
        if any(collinear(v[a], v[b]) for v in points):
            continue
        circles += 1
        options = []
        # Read the three edges from bases A, A and A+F*a.
        for q, w in ((a, b), (b, a), (subtract(b, a), subtract(ZERO, a))):
            if q in rare:
                options.append(None)
                continue
            valid = [
                t for t in feasible[q] if construct(delta(q), t, delta(w)) is not None
            ]
            if not valid:
                break
            options.append(valid)
        else:
            assert None not in options and len(options[0]) == 1
            selected[a, b] = options[0][0]
    assert (edges, circles, len(selected)) == (54, 46, 16)
    assert Counter(selected.values()) == {t: 2 for t in GROUP if set(t) <= {1, 11}}
    assert not any(
        (b, c) in selected for a, b in selected for x, c in selected if x == a and b < c
    )
    print(
        "three-candidate patterns after support, circle and cycle filters:",
        edges,
        circles,
        len(selected),
    )
    return selected


def rotate(mask, perm):
    return sum((mask >> j & 1) << i for i, j in enumerate(perm))


def certify():
    by = spectral_types()
    rare = exceptions(by)
    feasible, pairs = translations(by)
    selected = surviving(rare, feasible)
    for (a, b), t in selected.items():
        d, e = delta(a), delta(b)
        perm = shifted(12, GROUP, GROUP.index(t))
        assert all(e[i] == d[i] + d[perm[i]] for i in CELLS)
        base, free = construct(d, t)
        assert (
            (base.bit_count(), len(free), len(cycles(t)[0]))
            == feasible[a][t]
            == (468, 66, 12)
        )
        mask = rotate(base, perm)
        last = rotate(mask, perm)
        assert all(
            (mask >> i & 1) - (base >> i & 1) == d[i]
            and (last >> i & 1) - (base >> i & 1) == e[i]
            for i in CELLS
        )
        assert all(rotate(piece, perm) == piece for piece in free)
        observations(12, (base, mask, last))
    triple = Counter({468 + 12 * j: 16 * comb(66, j) for j in range(67)})
    assert triple.total() == 2**70
    double = Counter({v: pairs[v] - 3 * triple[v] for v in pairs})
    assert min(double.values()) >= 0 and all(v in pairs for v in triple)
    print("size-three classes", triple.total(), "minimum high count", min(triple))
    print("exactly two translates at volume 864", double[864])
    return triple, double


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    certify()
