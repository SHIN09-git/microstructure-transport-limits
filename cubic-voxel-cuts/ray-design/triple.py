"""Side-12 isotropic pairs invisible to finite projections and periodic triples.

Use --full to recompute all 12**6 entries directly by integer bit intersections.
The default test checks the half-period identity and all pairs instead.
"""

from argparse import ArgumentParser
from collections import Counter

from fibres import cells, index, supports, table
from four_paths import AXES, POINTS, N, components, high
from same_pairs import observations, shifted

# Each key labels one pair by the number of components of the rank-zero member.
# The words give the common phase on the 64 representative orbits.
WORDS = {
    55: "1101100111011110100101100101101011110111111110110011111101010001",
    29: "1010010110010010011010100010010110011110011010011011000011110101",
    41: "1010010110010010011010100010010110011110011011011010000011110101",
}
SIZES = {
    55: ({1: 36, 4: 12, 26: 6, 624: 1}, {1: 36, 4: 12, 780: 1}),
    29: ({3: 24, 4: 4, 776: 1},) * 2,
    41: ({3: 36, 4: 4, 740: 1},) * 2,
}
H = (6,) * 3


def quotient():
    return tuple(1 << max(0, p.count(1) - 1) for p in cells(3))


def half(p):
    return tuple((x + 6) % N for x in p)


def key(p):
    r = tuple(min(x, 11 - x) for x in p)
    return min(r, r[1:] + r[:1], r[2:] + r[:2]) + (sum(x >= 6 for x in p) % 2,)


def layout():
    plus, minus = supports(quotient(), table(3))
    assert plus.bit_count() == minus.bit_count() == 144
    assert {half(p) for p in high(plus)} == high(minus)
    keys = {key(p): key(half(p)) for p in set(POINTS) - high(plus | minus)}
    reps = sorted(k for k, v in keys.items() if k < v)
    assert (
        len(reps) == 64
        and len(keys) == 128
        and all(keys[v] == k for k, v in keys.items())
    )
    return plus, minus, keys, reps


def pair(label=55):
    return decode(WORDS[label])


def decode(word):
    assert len(word) == 64 and set(word) <= {"0", "1"}
    plus, minus, keys, reps = layout()
    common = {}
    for k, c in zip(reps, word, strict=True):
        common[k] = int(c)
        common[keys[k]] = 1 - int(c)
    fill = sum(
        1 << index(p, N) for p in set(POINTS) - high(plus | minus) if common[key(p)]
    )
    assert fill.bit_count() == 720
    return plus | fill, minus | fill


def verify_pair(label):
    return validate(pair(label), SIZES[label], label)


def validate(rows, sizes, name):
    observations(N, rows)
    for i, b in enumerate(rows):
        m = high(b)
        assert len(m) == 864
        assert {half(p) for p in m} == set(POINTS) - m
        assert {(y, z, x) for x, y, z in m} == m
        assert {(11 - x, 11 - y, z) for x, y, z in m} == m
        f = components(m)
        assert Counter(len(g) for g, _ in f) == sizes[i]
        if i:
            assert set(AXES) <= f[0][1]
        else:
            assert not any(w for _, w in f)
        e = components(m, 2)
        assert len(e) == 1
        print("pair", name, "rank", 3 * i, "sizes", sizes[i])
    return rows


def translates(a):
    for i in range(len(POINTS)):
        perm = shifted(N, POINTS, i)
        yield sum(1 << j for j, k in enumerate(perm) if a >> k & 1)


def direct(rows):
    a, b = rows
    left, right = list(translates(a)), list(translates(b))
    assert left[0] == a and right[0] == b
    pairs = [(a & x).bit_count() for x in left]
    count = 0
    for i, (u, v) in enumerate(zip(left, right, strict=True)):
        x, y = a & u, b & v
        diff = shifted(N, POINTS, index(tuple(-z % N for z in POINTS[i]), N))
        for j, (m, r) in enumerate(zip(left, right, strict=True)):
            value = (x & m).bit_count()
            assert value == (y & r).bit_count()
            assert 2 * value == pairs[i] + pairs[j] + pairs[diff[j]] - 864
            count += 1
    assert count == N**6
    print(count, "ordered displacement pairs checked directly", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    for label in WORDS:
        arrays = verify_pair(label)
        if args.full:
            direct(arrays)
