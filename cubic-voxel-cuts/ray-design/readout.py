"""Fixed or candidate-dependent phase-label probes on the registered 12^3 box.

The input candidates must already match the 13 exact finite projections and
the complete periodic triplet table. Coordinates start at zero. Bit index is
144*x + 12*y + z. This module needs only the Python standard library.
"""

from argparse import ArgumentParser
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path

N = 12
SINGLE = (0, 3, 4)
COMPACT = ((9, 8, 7), (10, 4, 5), (8, 9, 5), (11, 7, 5))
SURFACE = ((0, 3, 4), (6, 11, 4), (4, 5, 11), (7, 5, 0), (0, 8, 6))
BATCH = ((2, 4, 3), (5, 10, 7), (5, 11, 7), (10, 7, 3), (6, 1, 8), (7, 3, 1), (8, 4, 2))
LAYERS = {
    1: ((2, 4), (8, 5), (7, 8), (6, 8), (5, 7)),
    2: ((5, 8), (8, 7), (8, 4), (5, 3), (4, 8), (1, 4), (3, 4)),
    3: ((4, 10), (2, 6), (6, 9), (2, 4), (1, 5), (6, 1)),
    4: ((5, 11), (6, 0), (11, 6), (8, 9), (3, 5)),
    5: ((9, 1), (4, 11), (0, 4), (9, 8), (1, 7)),
}


def layer(x):
    if type(x) is not int or not 1 <= x <= 10:
        raise ValueError("a single outer face is insufficient, choose x=1..10")
    return tuple((x, y, z) for y, z in LAYERS[min(x, 11 - x)])


def index(p):
    if len(p) != 3 or not all(type(x) is int and 0 <= x < 12 for x in p):
        raise ValueError("each site requires three integers in [0,11]")
    return 144 * p[0] + 12 * p[1] + p[2]


def distance(errors=0, missing=0):
    if any(type(x) is not int or x < 0 for x in (errors, missing)):
        raise ValueError("provide nonnegative integer counts")
    return 2 * errors + missing + 1


def sequence():
    for perm in permutations(range(3)):
        for flips in product((0, 1), repeat=3):
            if sum(flips) % 2:
                continue
            for p in BATCH:
                yield tuple(
                    11 - p[i] if f else p[i] for i, f in zip(perm, flips, strict=True)
                )


def fixed(errors=0, missing=0):
    d = distance(errors, missing)
    if d > 192:
        raise ValueError("some candidates differ at just 192 sites")
    if d > 48:
        return plans()["box", d]
    return tuple(sequence())[: (7 * d + 1) // 2]


def surface(errors=0, missing=0):
    d = distance(errors, missing)
    if d > 36:
        raise ValueError("some candidates differ at just 36 surface sites")
    return SURFACE if d == 1 else plans()["surface", d]


@cache
def plans():
    out = {}
    for line in (
        Path(__file__).with_name("probe-plans.txt").read_text("ascii").splitlines()
    ):
        area, n, data = line.split()
        key = area, int(n)
        if key in out or len(data) != 432:
            raise ValueError("bad site catalogue")
        out[key] = tuple(sites(int(data, 16)))
    return out


def sites(bits):
    if type(bits) is not int or not 0 <= bits < 1 << 1728:
        raise ValueError("expected a nonnegative 1728-bit integer")
    while bits:
        t = bits & -bits
        bits -= t
        x, r = divmod(t.bit_length() - 1, 144)
        y, z = divmod(r, 12)
        yield (x, y, z)


def validate(rows):
    if not 1 <= len(rows) <= 3 or len(set(rows)) != len(rows):
        raise ValueError("provide one to three distinct candidates")
    if any(type(x) is not int or not 0 <= x < 1 << 1728 for x in rows):
        raise ValueError("expected 1728-bit nonnegative integers")


def after_data(rows, errors=0, missing=0):
    """Choose sites after the exact data have determined the candidate list."""
    validate(rows)
    d = distance(errors, missing)
    if len(rows) == 1:
        return ()
    if len(rows) == 2:
        p = list(sites(rows[0] ^ rows[1]))
        if len(p) < d:
            raise ValueError("pair too close for distinct sites")
        return tuple(p[:d])
    if d > 192:
        raise ValueError("too few distinct sites")
    chosen = []
    for j in range(3):
        a, b, c = rows[j], rows[(j + 1) % 3], rows[(j + 2) % 3]
        p = list(sites((a ^ b) & (a ^ c)))
        k = (d + (j != 0)) // 2 if d <= 60 else (30 if len(p) == 30 else d - 30)
        if len(p) < k:
            raise ValueError("not enough sites for this three-way design")
        chosen.extend(p[:k])
    return tuple(chosen)


def word(mask, positions):
    return "".join(str(mask >> index(p) & 1) for p in positions)


def identify(rows, positions, reading, errors=0):
    """Return a unique compatible index, otherwise None. A question mark is an erasure."""
    validate(rows)
    d = distance(errors, reading.count("?"))
    if len(positions) != len(reading) or set(reading) - set("01?"):
        raise ValueError("use one of 0, 1, ? per position")
    words = [word(row, positions) for row in rows]

    def differences(a, b):
        return sum(x != "?" and x != y for x, y in zip(a, b, strict=True))

    if any(differences(a, b) < d for a, b in combinations(words, 2)):
        raise ValueError("insufficient guaranteed distance for these inputs")
    found = [i for i, s in enumerate(words) if differences(reading, s) <= errors]
    return found[0] if len(found) == 1 else None


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--errors", type=int, default=0)
    parser.add_argument("--missing", type=int, default=0)
    parser.add_argument(
        "--layout", choices=["fixed", "compact", "surface", "layer"], default="fixed"
    )
    parser.add_argument("--x", type=int, default=1)
    a = parser.parse_args()
    if a.layout not in ("fixed", "surface") and (a.errors or a.missing):
        parser.error("use fixed or surface to allow noise")
    try:
        if a.layout == "layer":
            coords = layer(a.x)
        elif a.layout == "fixed":
            coords = fixed(a.errors, a.missing)
        elif a.layout == "surface":
            coords = surface(a.errors, a.missing)
        else:
            coords = COMPACT
    except ValueError as exc:
        parser.error(str(exc))
    print("x,y,z")
    for p in coords:
        print(*p, sep=",")
