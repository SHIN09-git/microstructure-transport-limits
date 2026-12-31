"""Stand-alone audit of samples.csv. No imports from the construction or solver.

Uses weighted disjoint sets for the face winding ranks and a separable exact
Fourier transform modulo a prime larger than every possible count.
"""

from collections import Counter
from csv import reader
from itertools import product
from math import isqrt
from pathlib import Path

N = 12
PTS = tuple(product(range(N), repeat=3))
V = len(PTS)
ALL = (1 << V) - 1
LABELS = tuple(
    k + "_" + str(i) for k in ("W73", "F1", "T55", "T29", "T41") for i in (0, 3)
) + ("R0", "R1", "R2", "R3", "L0", "L1", "L2")
P = 2017


def index(p):
    x, y, z = p
    return (x % N) * 144 + (y % N) * 12 + z % N


def read():
    bits = [0] * len(LABELS)
    with (
        Path(__file__)
        .with_name("samples.csv")
        .open(encoding="ascii", newline="") as stream
    ):
        rows = reader(stream)
        assert next(rows) == ["x", "y", "z", *LABELS]
        for i, (p, row) in enumerate(zip(PTS, rows, strict=True)):
            assert row[:3] == list(map(str, p))
            for j, b in enumerate(row[3:]):
                assert b in ("0", "1")
                bits[j] |= int(b) << i
            assert len(row) == 3 + len(bits)
    assert len(set(bits)) == 17
    assert [m.bit_count() for m in bits] == [864] * 10 + [448] * 4 + [468] * 3
    return bits


def add(p, q):
    return tuple(a + b for a, b in zip(p, q, strict=True))


def sub(p, q):
    return tuple(a - b for a, b in zip(p, q, strict=True))


def topology(mask):
    # link[i] is the displacement of site i from its parent in an infinite lift.
    parent = list(range(V))
    link = [(0, 0, 0)] * V
    sites = [i for i in range(V) if mask >> i & 1]
    cycles = set()

    def find(i):
        root = i
        offset = (0, 0, 0)
        while root != parent[root]:
            offset = add(offset, link[root])
            root = parent[root]
        parent[i], link[i] = root, offset
        return root, offset

    for i in sites:
        for step in ((0, 0, 1), (0, 1, 0), (1, 0, 0)):
            j = index(add(PTS[i], step))
            if not (mask >> j & 1):
                continue
            a, u = find(i)
            b, v = find(j)
            shift = sub(add(u, step), v)
            if a == b:
                assert all(x % N == 0 for x in shift)
                cycles.add(shift)
            else:
                parent[b] = a
                link[b] = shift
    basis = {}
    for w in sorted(cycles):
        for j in range(3):
            if not w[j]:
                continue
            if j not in basis:
                basis[j] = w
                break
            u = basis[j]
            w = tuple(a * u[j] - b * w[j] for a, b in zip(w, u, strict=True))
    sizes = Counter(find(i)[0] for i in sites)
    return len(basis), Counter(sizes.values())


def views(masks):
    directions = [v for v in product((-1, 0, 1), repeat=3) if v > (0, 0, 0)]
    assert len(directions) == 13
    lines = []
    for d in directions:
        # Walk every finite line from its unique entry site.
        covered = 0
        for p in PTS:
            if all(0 <= v < 12 for v in sub(p, d)):
                continue
            t = p
            line = 0
            while all(0 <= v < 12 for v in t):
                line |= 1 << index(t)
                t = add(t, d)
            assert not line & covered
            covered |= line
            lines.append(line)
        assert covered == ALL
    assert len(lines) == 3676
    return [[(m & line).bit_count() for line in lines] for m in masks]


def transform(mask):
    assert P > V and all(P % d for d in range(2, isqrt(P) + 1))
    root = next(
        a
        for a in range(2, P)
        if pow(a, 12, P) == 1 and pow(a, 6, P) != 1 and pow(a, 4, P) != 1
    )
    w = [[pow(root, i * j, P) for j in range(N)] for i in range(N)]
    vector = [mask >> i & 1 for i in range(V)]
    for h in (1, 12, 144):
        for i in range(V):
            if i // h % N:
                continue
            line = vector[i : i + N * h : h]
            vector[i : i + N * h : h] = [
                sum(a * b for a, b in zip(row, line, strict=True)) % P for row in w
            ]
    assert vector[0] == mask.bit_count()
    return vector


def bispectrum(a, b):
    # The inverse on the 6-dimensional group exists since P is coprime to 12.
    checks = 0
    for i, (x, y, z) in enumerate(PTS):
        if a[i] == b[i] == 0:
            checks += V
            continue
        for j, (u, v, w) in enumerate(PTS):
            k = ((-x - u) % 12) * 144 + ((-y - v) % 12) * 12 + (-z - w) % 12
            assert (a[i] * a[j] * a[k] - b[i] * b[j] * b[k]) % P == 0
            checks += 1
    assert checks == V**2


def windows(m):
    offsets = list(product((0, 1), repeat=3))
    return Counter(
        sum(((m >> index(add(p, t))) & 1) << j for j, t in enumerate(offsets))
        for p in PTS
    )


def verify():
    rows = read()
    charts = views(rows)
    spectra = list(map(transform, rows))
    minus = [index((-x, -y, -z)) for x, y, z in PTS]
    powers = [[a[i] * a[j] % P for i, j in enumerate(minus)] for a in spectra]
    groups = [(i, i + 1) for i in range(0, 10, 2)] + [(10, 11, 12, 13), (14, 15, 16)]
    assert len({tuple(charts[g[0]]) for g in groups}) == len(groups)
    for group in groups:
        i = group[0]
        for j in group[1:]:
            assert charts[i] == charts[j] and powers[i] == powers[j]
            if i != 10:
                bispectrum(spectra[i], spectra[j])
    for i in range(14, 16):
        assert all(
            (rows[i] >> index((x + 1, y + 1, z + 1)) & 1) == (rows[i + 1] >> j & 1)
            for j, (x, y, z) in enumerate(PTS)
        )
    print(
        "13 finite views per specimen, full pair spectra, 7 full bispectrum comparisons passed",
        flush=True,
    )
    for i, m in enumerate(rows):
        r, groups = topology(m)
        low, ls = topology(ALL ^ m)
        if i < 10:
            assert r == 3 * (i % 2) and (low, ls) == (r, groups)
            for j, (x, y, z) in enumerate(PTS):
                bit = m >> j & 1
                assert (
                    bit
                    == (m >> index((y, z, x)) & 1)
                    == (m >> index((11 - x, 11 - y, z)) & 1)
                )
                assert bit != (m >> index((x + 6, y + 6, z + 6)) & 1)
        elif i < 14:
            assert r == i - 10 and low == 3 and ls == {1280: 1}
        if i < 2:
            assert groups == {1: 68, 9: 4, 760: 1}
        print(
            LABELS[i],
            "face ranks high/low",
            r,
            low,
            "components",
            groups.total(),
            ls.total(),
        )
    a, b = map(windows, rows[:2])
    assert len(a) == 232 and a == b and a.total() == V
    assert (rows[0] ^ rows[1]).bit_count() == 288
    print("W73 window histogram and 288-site difference passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
