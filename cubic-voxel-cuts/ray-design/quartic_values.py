"""Evaluate the supplementary spectrum in Z[z]/(z**4-z**2+1), z=exp(i*pi/6)."""

from functools import reduce
from itertools import combinations

from four_paths import AXES, high
from fourth import measurements
from triple import WORDS, pair


def reduce_power(row):
    # z^4 = z^2 - 1
    for j in range(len(row) - 1, 3, -1):
        row[j - 2] += row[j]
        row[j - 4] -= row[j]
    return tuple(row[:4])


def multiply(a, b):
    c = [0] * 7
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return reduce_power(c)


def values(mask, terms):
    t = {k for row in terms for k in row}
    freq = {}
    for a, b, c in t:
        hist = [0] * 12
        for x, y, z in mask:
            hist[(x * a + y * b + z * c) % 12] += 1
        freq[a, b, c] = reduce_power(hist)
    return [reduce(multiply, (freq[k] for k in row)) for row in terms]


def square(mask, i, j):
    def step(p, d):
        return tuple((x + s) % 12 for x, s in zip(p, d, strict=True))

    x, y = AXES[i], AXES[j]
    return sum(
        step(p, x) in mask and step(p, y) in mask and step(step(p, x), y) in mask
        for p in mask
    )


def verify():
    terms = measurements()
    for number in WORDS:
        left, right = map(high, pair(number))
        x, y = values(left, terms), values(right, terms)
        changed = [i for i, (a, b) in enumerate(zip(x, y, strict=True)) if a != b]
        assert changed
        counts = {
            tuple(square(t, i, j) for t in (left, right))
            for i, j in combinations(range(3), 2)
        }
        assert counts == {{55: (172, 160), 29: (80, 72), 41: (96, 88)}[number]}
        j = changed[0]
        print(
            number,
            "squares",
            counts,
            "changed products",
            len(changed),
            "first line",
            j + 1,
            x[j],
            y[j],
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
