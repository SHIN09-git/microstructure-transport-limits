"""Optimal single periodic motif counts for the finite panel in samples.csv.

Default checks explicit examples by site iteration. --full independently
checks the panel, enumerates all three-point probes on R, and proves the
four-point bounds by translation, phase and rotation reductions.
"""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations, pairwise, product

from check_samples import ALL, LABELS, PTS, N, V, add, index, read, verify

ZERO = (0, 0, 0)
H = (6, 6, 6)
PAIR_OPTIMA = (
    ((0, 1, 4), (2, 6, 4), (2, 7, 0)),
    ((0, 0, 4), (2, 5, 1), (4, 1, 7)),
    ((0, 3, 3), (3, 0, 9), (3, 3, 6)),
    ((0, 1, 5), (5, 0, 11), (5, 1, 6)),
    ((0, 2, 4), (2, 6, 4), (2, 8, 0)),
)
GAPS = (28, 34, 36, 40, 44)
COMMON = ((0, 0, 3), (0, 6, 1), (0, 6, 10))
TEN = ((0, 0, 4), (0, 0, 8), (3, 0, 2))
RANK = ((0, 1, 3), (1, 6, 9), (4, 9, 7))
HIGH = ((3, 6, 8), (9, 9, 6), (6, 3, 2))
PANEL = ((6, 3, 6), (3, 2, 6), (9, 10, 8))
THREE = ((1, 1, 3), (10, 10, 5))


def gap(values):
    return min(y - x for x, y in pairwise(sorted(values)))


def direct(rows, offsets, labels):
    assert len(labels) == len(offsets) + 1
    addresses = [[index(add(p, t)) for t in (ZERO, *offsets)] for p in PTS]
    return [
        sum(
            all((m >> i & 1) == label for i, label in zip(indices, labels, strict=True))
            for indices in addresses
        )
        for m in rows
    ]


def identify(values, observation, tolerance):
    """All registered labels consistent with the panel and absolute error bound."""
    if not 0 <= observation <= V or tolerance < 0:
        raise ValueError("provide a count in 0..1728 and a nonnegative error bound")
    return [
        name
        for name, value in zip(LABELS, values, strict=True)
        if abs(value - observation) <= tolerance
    ]


def examples(rows):
    for j, s in enumerate(PAIR_OPTIMA):
        vals = direct(rows[2 * j : 2 * j + 2], s, (1, 1, 1, 1))
        assert gap(vals) == GAPS[j]
        print("pair", j, vals, "spacing", gap(vals))
    v = direct(rows[:10], COMMON, (1, 1, 1, 1))
    assert min(abs(a - b) for a, b in zip(v[::2], v[1::2], strict=True)) == 12
    print("minimum spacing across five known pairs 12", v)
    v = direct(rows[:10], TEN, (1, 1, 1, 1))
    assert gap(v) == 8
    print("ten-sample spacing 8", v)
    v = direct(rows[:10], RANK, (1, 0, 0, 0))
    assert min(v[::2]) == 112 and max(v[1::2]) == 108
    print("rank split gap 4", v)
    for s, labels, g in [(PANEL, (0, 0, 0, 1), 6), (HIGH, (1, 1, 1, 1), 4)]:
        v = direct(rows, s, labels)
        assert v[14:] == [v[14]] * 3 and gap(v[:15]) == g
        print("15-material spacing", g, v[:15])
    values = direct(rows, PANEL, (0, 0, 0, 1))
    for i, v in enumerate(values):
        for e in range(-2, 3):
            assert identify(values, v + e, 2) == (
                [LABELS[i]] if i < 14 else list(LABELS[14:])
            )
    assert identify(values, 129, 3) == ["W73_0", "W73_3"]
    assert not identify(values, 129, 2)
    v = direct(rows[10:14], THREE, (1, 1, 1))
    assert v == [48, 33, 40, 26] and gap(v) == 7
    print("R spacing 7", v)


@cache
def bands(width):
    # One low sub-block per group of N sub-blocks.
    return ALL // ((1 << (N * width)) - 1) * ((1 << width) - 1)


def step(a, width):
    wrap = bands(width)
    return (a >> width) & ~(wrap << ((N - 1) * width)) | (a & wrap) << ((N - 1) * width)


def translates(mask):
    rows = [mask]
    for width in (144, 12, 1):
        out = []
        for m in rows:
            z = m
            for _ in range(N):
                out.append(z)
                z = step(z, width)
            assert z == m
        rows = out
    assert len(rows) == V
    for p in ((0, 0, 0), (2, 5, 11), (9, 10, 8), (11, 11, 11)):
        assert all(
            (a >> index(p) & 1) == (mask >> index(add(p, d)) & 1)
            for a, d in zip(rows, PTS, strict=True)
        )
    return rows


def triples(S):
    best = 0
    winners = []
    for i in range(1, V):
        prefix = [(s[0] & s[i], s) for s in S]
        for j in range(i + 1, V):
            a, b, c, d = sorted((x & s[j]).bit_count() for x, s in prefix)
            margin = min(b - a, c - b, d - c)
            if margin > best:
                winners = []
                best = margin
            if margin == best:
                winners.append((PTS[i], PTS[j]))
    motif = (ZERO, *THREE)
    expected = {
        tuple(
            sorted(
                tuple((u - v) % 12 for u, v in zip(q, p, strict=True))
                for q in motif
                if q != p
            )
        )
        for p in motif
    }
    assert best == 7 and set(winners) == expected and len(winners) == 3
    print("R triple maximum", best, "ordered by origin", winners, flush=True)


def half_index(x, y, z):
    """Canonical representative of a displacement modulo the phase exchange h."""
    x %= 12
    if x >= 6:
        x -= 6
        y += 6
        z += 6
    return 144 * x + 12 * (y % 12) + z % 12


def rotation(p, k, signs):
    return tuple((p[(i + k) % 3] * s) % N for i, s in enumerate(signs))


ROTATIONS = [
    (k, s)
    for k in range(3)
    for s in product((-1, 1), repeat=3)
    if s[0] * s[1] * s[2] == 1
]


def representatives():
    """Every unordered shape with distinct classes has at least one visit."""
    size = V // 2
    points = PTS[:size]
    axis = [
        min(
            half_index(*(s * v for v in rotation(p, k, f)))
            for k, f in ROTATIONS
            for s in (-1, 1)
        )
        for p in points
    ]
    dist = [
        [axis[half_index(x - u, y - v, z - w)] for x, y, z in points]
        for u, v, w in points
    ]
    assert sum(i == a for i, a in enumerate(axis) if i) == 59
    for a in range(1, size):
        if axis[a] != a:
            continue
        allowed = [b for b in range(a + 1, size) if axis[b] >= a and dist[a][b] >= a]
        for j, b in enumerate(allowed):
            row = dist[b]
            tail = [c for c in allowed[j + 1 :] if row[c] >= a]
            if tail:
                yield a, b, tail


def lifts(a, b, c, flags, values, extra):
    """Restore the 12 rotations and any lifts required by the extra samples."""
    ten_gap = gap(values)
    assert 5 <= ten_gap <= 8
    # To exclude all-high spacing >4 only the all-high assignment is needed.
    # To exclude arbitrary-label spacing >6 use all assignments.
    assignments = list(product((0, 1), repeat=4)) if ten_gap >= 7 else [(0, 0, 0, 0)]
    for k, signs in ROTATIONS:
        pts = [rotation(PTS[i], k, signs) for i in (a, b, c)]
        for h in assignments:
            j, l, m = [
                index(add(p, H)) if label ^ flip ^ h[0] else index(p)
                for p, label, flip in zip(pts, h[1:], flags, strict=True)
            ]
            f, g, r, z = tuple(-x for x in h)
            y = [
                ((s[0] ^ f) & (s[j] ^ g) & (s[l] ^ r) & (s[m] ^ z) & ALL).bit_count()
                for s in extra
            ]
            assert gap(values + y) <= (6 if any(h) else 4)


def panel(S):
    # The first 10 specimens have a common half-period exchanging the phases.
    main = S[:10]
    extra = S[10:15]
    assert all(
        s[index(add(p, H))] == ALL ^ s[i] for s in main for i, p in enumerate(PTS)
    )
    tested = 0
    per = [0] * 5
    universal = 0
    bins = Counter()
    for a, b, tail in representatives():
        tested += len(tail)
        pref = [s[0] & s[a] & s[b] for s in main]
        rows = list(zip(pref[::2], pref[1::2], main[::2], main[1::2], strict=True))
        # Complementing a label negates the difference within a pair.
        # Its magnitude can therefore be tested before expanding assignments.
        for h, (u, v, left, right) in enumerate(rows):
            best = per[h]
            for c in tail:
                margin = abs((u & left[c]).bit_count() - (v & right[c]).bit_count())
                best = max(best, margin)
            per[h] = best
        for c in tail:
            least = V
            for u, v, left, right in rows:
                margin = abs((u & left[c]).bit_count() - (v & right[c]).bit_count())
                if margin < 5:
                    break
                least = min(least, margin)
            else:
                universal = max(universal, least)
                # A whole complement has no effect on the ten counts.
                for flags in product((0, 1), repeat=3):
                    i, j, l = tuple(-x for x in flags)
                    values = [
                        (s[0] & (s[a] ^ i) & (s[b] ^ j) & (s[c] ^ l)).bit_count()
                        for s in main
                    ]
                    # A single common threshold for the two rank classes.
                    r = values[::2]
                    s3 = values[1::2]
                    assert max(min(r) - max(s3), min(s3) - max(r)) <= 4
                    d = gap(values)
                    assert d <= 8
                    if d >= 5:
                        bins[d] += 1
                        lifts(a, b, c, flags, values, extra)
    assert tested == 5932583 and tuple(per) == GAPS and universal == 12
    assert bins == {5: 964, 6: 106, 7: 4, 8: 7}
    print(
        "reduced four-point checks",
        tested,
        "pair maxima",
        per,
        "common margin",
        universal,
    )
    print("ten-panel gaps at least five", bins)


def compact(S):
    """Non-periodic diameter bound on representatives, counts remain periodic."""
    candidates = [
        p
        for p in product(range(-2, 3), repeat=3)
        if p > ZERO and sum(x * x for x in p) <= 5
    ]
    best = [[0, 0] for _ in range(6)]
    for a, b, c in combinations(candidates, 3):
        d = max(
            sum((x - y) ** 2 for x, y in zip(p, q, strict=True))
            for p, q in combinations((ZERO, a, b, c), 2)
        )
        if d > 5:
            continue
        i, j, k = map(index, (a, b, c))
        y = [(s[0] & s[i] & s[j] & s[k]).bit_count() for s in S[:10]]
        margins = [abs(x - z) for x, z in zip(y[::2], y[1::2], strict=True)]
        best[d][0] = max(best[d][0], margins[0])
        best[d][1] = max(best[d][1], min(margins))
    assert best[:4] == [[0, 0]] * 4 and best[4:] == [[4, 2], [12, 8]]
    print("sharp diameter 2 and sqrt(5) margins for W73 and all five pairs", best[4:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument(
        "--count",
        type=int,
        help="measured count of the low-low-low-high pattern on the 15-material panel",
    )
    parser.add_argument(
        "--error", type=int, default=2, help="absolute count tolerance, default 2"
    )
    args = parser.parse_args()
    rows = read()
    if args.count is not None:
        if not 0 <= args.count <= V or args.error < 0:
            parser.error("provide a count in 0..1728 and a nonnegative error bound")
        possible = identify(direct(rows, PANEL, (0, 0, 0, 1)), args.count, args.error)
        print("compatible samples:", ", ".join(possible) if possible else "none")
    if args.count is None or args.full:
        examples(rows)
    if args.full:
        verify()
        S = [translates(m) for m in rows]
        triples(S[10:14])
        compact(S)
        panel(S)
