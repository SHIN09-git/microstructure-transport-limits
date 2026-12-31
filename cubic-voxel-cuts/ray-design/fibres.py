"""All binary ambiguities of the 13 finite projections through side 12.

Run with Python >=3.10, no third-party dependencies. Coordinates in the quotient
are lexicographically ordered. A class (fibre) is a set of binary arrays with
the same labelled projection data, without quotienting out any symmetries.
"""

from collections import Counter
from itertools import product
from math import comb

from voxel_data import small


def cells(m):
    return list(product(range(m), repeat=3))


def index(p, n):
    x, y, z = p
    return (x * n + y) * n + z


def table(m, kernel=None):
    """Integer convolution columns. The indices fit in a cube of side m+9."""
    n = m + 9
    f = small() if kernel is None else kernel
    taps = [(index(p, n), v) for p, v in sorted(f.items())]
    return [[(index(s, n) + i, v) for i, v in taps] for s in cells(m)]


def quotients(m, order=None):
    """Generate exactly one orientation of each nonzero admissible difference."""
    n = m + 9
    cols = table(m)
    if order is None:
        order = list(range(m**3))
    assert sorted(order) == list(range(m**3))
    last = [-1] * (n**3)
    for j in order:
        for k, _ in cols[j]:
            last[k] = j
    final = [[(k, v) for k, v in col if last[k] == j] for j, col in enumerate(cols)]
    assert all(final)
    partial = [0] * (n**3)
    q = [0] * (m**3)

    def extend(depth, nonzero):
        if depth == len(order):
            if nonzero:
                yield tuple(q)
            return
        j = order[depth]
        # Each final entry imposes -1 <= partial[k] + v*q[j] <= 1, v=+/-1.
        k, v = final[j][0]
        t = -partial[k] * v
        lo = t - 1 if nonzero else max(0, t - 1)
        hi = t + 1
        for k, v in final[j][1:]:
            t = -partial[k] * v
            lo = max(lo, t - 1)
            hi = min(hi, t + 1)
            if lo > hi:
                return
        for u in range(lo, hi + 1):
            q[j] = u
            if u:
                for k, v in cols[j]:
                    partial[k] += u * v
            yield from extend(depth + 1, nonzero or u != 0)
            if u:
                for k, v in cols[j]:
                    partial[k] -= u * v
        q[j] = 0

    yield from extend(0, False)


def supports(q, cols):
    """Positive and negative sites in F*Q, packed as two nonnegative integers."""
    counts = Counter()
    for u, col in zip(q, cols, strict=True):
        if u:
            for k, v in col:
                counts[k] += u * v
    assert all(abs(x) <= 1 for x in counts.values())
    x = sum(1 << i for i, t in counts.items() if t == 1)
    y = sum(1 << i for i, t in counts.items() if t == -1)
    assert x.bit_count() == y.bit_count() > 0
    return x, y


def patterns(pairs):
    """Yield (ordered indices, forced empty mask, forced full mask) at the base."""
    links = []
    for i, (x, y) in enumerate(pairs):
        links.append(
            {
                j
                for j in range(i + 1, len(pairs))
                if not (x & pairs[j][1] or y & pairs[j][0])
            }
        )

    def visit(candidates, chosen, empty, full):
        yield chosen, empty, full
        for i in candidates:
            x, y = pairs[i]
            yield from visit(candidates & links[i], chosen + (i,), empty | x, full | y)

    yield from visit(set(range(len(pairs))), (), 0, 0)


def census(n):
    """Histogram by subset size, forced empty and forced full. Keep all maximum patterns."""
    m = n - 9
    qs = sorted(quotients(m))
    cols = table(m)
    pairs = [supports(q, cols) for q in qs]
    hist = Counter()
    maximum = []
    size = 0
    for chosen, x, y in patterns(pairs):
        k = 1 + len(chosen)
        hist[k, x.bit_count(), y.bit_count()] += 1
        if k > size:
            size = k
            maximum = []
        if k == size:
            maximum.append(tuple(qs[i] for i in chosen))
    return hist, sorted(maximum)


def subsets(n, hist, volume=None):
    """Binomial moments. An unspecified volume sums over all phase fractions."""
    counts = Counter()
    for (k, zero, one), freq in hist.items():
        free = n**3 - zero - one
        if volume is None:
            counts[k] += freq * (1 << free)
        elif one <= volume <= one + free:
            counts[k] += freq * comb(free, volume - one)
    return counts


def invert(moments):
    """Recover numbers of projection classes, indexed by exact multiplicity."""
    counts = {}
    for k in range(max(moments), 0, -1):
        counts[k] = moments[k] - sum(comb(j, k) * num for j, num in counts.items())
        assert counts[k] >= 0
    return counts


def specimens(n, pattern, fill=0):
    """Build a complete list for a maximum pattern or a subset for any pattern."""
    cols = table(n - 9)
    pairs = [supports(q, cols) for q in pattern]
    empty = full = 0
    for x, y in pairs:
        empty |= x
        full |= y
    assert not empty & full and not fill & (empty | full) and 0 <= fill < 1 << (n**3)
    base = full | fill
    return [base] + [(base | x) & ~y for x, y in pairs]


def report(n):
    hist, maxima = census(n)
    total = invert(subsets(n, hist))
    half = invert(subsets(n, hist, n**3 // 2))
    kmax = max(total)
    print("n", n, "max", kmax, "patterns", len(maxima))
    print(
        "subsets",
        [sum(t for (j, _, _), t in hist.items() if j == k) for k in range(1, kmax + 1)],
    )
    print(
        "min marked", [min(y for j, _, y in hist if j == k) for k in range(1, kmax + 1)]
    )
    for nums in total, half:
        rate = sum(j * t for j, t in nums.items() if j > 1) / sum(
            j * t for j, t in nums.items()
        )
        print(f"ambiguous fraction {rate:.8e}")
    return hist, maxima


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    for n, k, p, marked in ((10, 2, 1, 96), (11, 5, 48, 240), (12, 12, 24, 420)):
        hist, maxima = report(n)
        assert {key: value for key, value in hist.items() if key[0] >= k} == {
            (k, marked, marked): p
        }
        assert len(maxima) == p
        assert sum(j * t for j, t in invert(subsets(n, hist)).items()) == 1 << (n**3)
