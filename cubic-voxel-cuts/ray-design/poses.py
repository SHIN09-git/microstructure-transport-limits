"""One four-site count with unknown cubic orientation on five known pairs.

Use --full for the upper bounds. The quick pass evaluates the attaining
patterns in all 48 signed coordinate frames directly from the CSV.
"""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations, product

from check_samples import LABELS, PTS, N, V, index, read, verify
from motifs import PAIR_OPTIMA, direct, representatives, translates

# Order: proper rotations with a lookup or a threshold, then all signed
# permutations with a lookup or a threshold. Thresholds can depend on the pair.
SINGLE = (16, 14, 14, 8)
SHARED = (7, 6, 6, 4)
SQUARE = ((0, 0, 2), (0, 2, 0), (0, 2, 2))
TEN = (64, 60, 116, 120, 164, 160, 100, 92, 80, 84)

# Positions after the high origin, encoded as 144*x+12*y+z, and their labels.
WITNESSES = (
    ((14, 512, 522), (0, 1, 0)),
    ((4, 341, 611), (1, 1, 1)),
    ((14, 66, 80), (0, 1, 0)),
    ((2, 75, 77), (1, 1, 0)),
    ((13, 39, 517), (1, 0, 1)),
    ((3, 199, 596), (1, 1, 1)),
    ((15, 187, 770), (1, 1, 0)),
    ((2, 24, 26), (1, 1, 1)),
)


def frames():
    for p in permutations(range(3)):
        inv = sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        for s in product((1, -1), repeat=3):
            det = (-1) ** inv * s[0] * s[1] * s[2]
            yield p, s, det


def apply(v, p, s):
    return tuple(v[i] * sign % N for i, sign in zip(p, s, strict=True))


def coset(v, g):
    """Representatives modulo the 12 common tetrahedral rotations."""
    x, y, z = v
    return ((x, y, z), (-y, -x, -z), (y, x, z), (-x, -y, -z))[g]


def scores(a, b):
    """For possibly different unknown orientations on the two hypotheses."""
    lookup = min(abs(x - y) for x in a for y in b)
    threshold = max(0, min(a) - max(b), min(b) - max(a))
    return lookup, threshold


def square_counts(rows):
    values = tuple(direct(rows, SQUARE, (1, 0, 0, 1)))
    assert values == TEN
    return values


def ten_gap(targets):
    """Minimum difference, with unrelated poses for the two samples."""
    return min(abs(x - y) for a, b in combinations(targets, 2) for x in a for y in b)


def examples(rows):
    values = square_counts(rows)
    for p, s, _ in frames():
        assert (
            tuple(direct(rows, [apply(v, p, s) for v in SQUARE], (1, 0, 0, 1)))
            == values
        )
    assert ten_gap([[z] for z in values]) == 4
    print("checkerboard square, all 48 frames", values)

    for n, (pos, flags) in enumerate(WITNESSES):
        points = tuple(PTS[i] for i in pos)
        width = 2 if n < 4 else 10
        targets = [[] for _ in range(width)]
        signed = n % 4 >= 2
        for p, s, det in frames():
            if det < 0 and not signed:
                continue
            moved = [apply(v, p, s) for v in points]
            vals = direct(rows[:width], moved, (1, *flags))
            for a, v in zip(targets, vals, strict=True):
                a.append(v)
        assert all(len(a) == (48 if signed else 24) for a in targets)
        margin = min(
            scores(a, b)[n % 2]
            for a, b in zip(targets[::2], targets[1::2], strict=True)
        )
        assert margin == (SINGLE + SHARED)[n]
        print(n + 1, points, (1, *flags), margin, [sorted(set(a)) for a in targets])
    assert all(len(set(a)) == 1 for a in targets)
    assert [a[0] for a in targets] == [240, 236, 116, 120, 84, 80, 52, 44, 48, 52]
    # A pose where the calibrated W73 maximum cannot tell the two apart.
    moved = [tuple(x % N for x in coset(p, 1)) for p in PAIR_OPTIMA[0]]
    assert direct(rows[:2], moved, (1, 1, 1, 1)) == [116, 116]


def template(rows):
    counts = Counter()
    for p, s, det in frames():
        # Even axis permutation and positive sign product define the common
        # subgroup. The two parity bits specify the coset.
        sign = s[0] * s[1] * s[2]
        g = {(1, 1): 0, (1, -1): 1, (-1, 1): 2, (-1, -1): 3}[det, sign]
        counts[g] += 1
        for m in rows:
            # Matrices act on offsets. Center the action on the sample at
            # (5.5,5.5,5.5) so negative axes reflect cells as i -> 11-i.
            for v in PTS:
                w = tuple(
                    v[j] if k == 1 else 11 - v[j] for j, k in zip(p, s, strict=True)
                )
                u = tuple(11 + x for x in coset(v, g)) if g in (1, 3) else coset(v, g)
                assert (m >> index(w) & 1) == (m >> index(u) & 1)
    assert counts == {0: 12, 1: 12, 2: 12, 3: 12}
    shifts = [translates(m) for m in rows]
    out = []
    for g in range(4):
        perm = [index(tuple(x % N for x in coset(v, g))) for v in PTS]
        out.append([[s[i] for i in perm] for s in shifts])
    return out


def compact(tables):
    """All shapes of squared diameter < 8. No rotation reduction of shapes."""

    def dist(p, q):
        return sum((x - y) ** 2 for x, y in zip(p, q, strict=True))

    zero = (0, 0, 0)
    pts = [p for p in product(range(-2, 3), repeat=3) if p > zero and dist(p, zero) < 8]
    tally = Counter()
    best = Counter()
    for xyz in combinations(pts, 3):
        d = max(dist(x, y) for x, y in combinations((zero, *xyz), 2))
        if d >= 8:
            continue
        tally[d] += 1
        a, b, c = map(index, xyz)
        for i, j, k in product((0, -1), repeat=3):
            pairs = []
            for f in range(10):
                counts = []
                for t in tables:
                    s = t[f]
                    counts.append(
                        (s[0] & (s[a] ^ i) & (s[b] ^ j) & (s[c] ^ k)).bit_count()
                    )
                pairs.append(counts)
                if f == 1:
                    for n in (2, 4):
                        best[d, n, 2] = max(
                            best[d, n, 2], scores(pairs[0][:n], counts[:n])[0]
                        )
                if any(scores(counts[:2], p[:2])[0] == 0 for p in pairs[:-1]):
                    break
            else:
                for n in (2, 4):
                    best[d, n, 10] = max(
                        best[d, n, 10], ten_gap([p[:n] for p in pairs])
                    )
    assert tally == {2: 13, 3: 54, 4: 69, 5: 648, 6: 2228}
    for n in (2, 4):
        assert [best[d, n, 10] for d in (2, 3, 4, 5, 6)] == [0, 0, 0, 1, 2]
        assert [best[d, n, 2] for d in (2, 3, 4, 5)] == [0, 0, 0, 8]
    print("squared diameters below eight", tally, "ten-sample maxima 0 0 0 1 2")


def upper(rows):
    tables = template(rows)
    compact(tables)
    tested = expanded = 0
    for a, b, tail in representatives():
        tested += len(tail)
        # A same-pose difference bounds every score from above. Its magnitude
        # is invariant under any label flips because the triplets agree.
        screen = []
        for t in tables[:2]:
            for l, r in zip(t[::2], t[1::2], strict=True):
                screen.append((l[0] & l[a] & l[b], r[0] & r[a] & r[b], l, r))
        u, v, l, r = screen[0]
        for c in tail:
            first = abs((u & l[c]).bit_count() - (v & r[c]).bit_count())
            if first <= min(SHARED):
                continue
            # Screen separately so a small gap in another pair cannot
            # eliminate a W73-only improvement.
            x, y, p, q = screen[5]
            single = first > min(SINGLE) and abs(
                (x & p[c]).bit_count() - (y & q[c]).bit_count()
            ) > min(SINGLE)
            shared = all(
                abs((x & p[c]).bit_count() - (y & q[c]).bit_count()) > min(SHARED)
                for x, y, p, q in screen[1:10]
            )
            if not (single or shared):
                continue
            expanded += 1
            for i, j, k in product((0, -1), repeat=3):
                worst = [V] * 4
                proper = []
                for h in range(0, 10 if shared else 2, 2):
                    x, y = [
                        [
                            (s[0] & (s[a] ^ i) & (s[b] ^ j) & (s[c] ^ k)).bit_count()
                            for s in (t[f] for t in tables)
                        ]
                        for f in (h, h + 1)
                    ]
                    proper.extend([x[:2], y[:2]])
                    vals = (*scores(x[:2], y[:2]), *scores(x, y))
                    if h == 0:
                        assert all(v <= w for v, w in zip(vals, SINGLE, strict=True))
                    worst = list(map(min, worst, vals))
                    if worst[0] <= 4 and all(
                        v <= w for v, w in zip(worst, SHARED, strict=True)
                    ):
                        break
                if shared:
                    if worst[0] > 4:
                        assert len(proper) == 10 and ten_gap(proper) <= 4
                    assert all(v <= w for v, w in zip(worst, SHARED, strict=True))
    assert tested == 5932583 and expanded == 51148
    print(
        "verified orientation bounds",
        SINGLE,
        SHARED,
        "visited",
        tested,
        "expanded",
        expanded,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument(
        "--count", type=int, help="observed checkerboard count, ten samples only"
    )
    parser.add_argument("--error", type=int, default=1, help="absolute count tolerance")
    args = parser.parse_args()
    rows = read()[:10]
    if args.count is not None:
        if not 0 <= args.count <= V or args.error < 0:
            parser.error("provide a count in 0..1728 and a nonnegative error bound")
        possible = [
            name
            for name, v in zip(LABELS[:10], square_counts(rows), strict=True)
            if abs(v - args.count) <= args.error
        ]
        print("compatible samples:", ", ".join(possible) if possible else "none")
    if args.count is None or args.full:
        examples(rows)
    if args.full:
        verify()
        upper(rows)
