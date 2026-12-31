"""Two matched periodic triplet pairs under additional geometric constraints."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product

from cubical import homology
from four_paths import POINTS, components, high
from triple import decode, direct, validate

WORDS = {
    "W73": "1001101010010011100110111011101010001010011001101111010001011010",
    "F1": "0000000010101100101110110000100110111001001001101000000010111010",
}
SIZES = {"W73": {1: 68, 9: 4, 760: 1}, "F1": {864: 1}}


def pair(name="W73"):
    return decode(WORDS[name])


def translate(p, d):
    return tuple((x + y) % 12 for x, y in zip(p, d, strict=True))


def windows(mask, offsets):
    return Counter(
        sum(1 << i for i, d in enumerate(offsets) if translate(p, d) in mask)
        for p in POINTS
    )


def verify(name):
    rows = validate(pair(name), (SIZES[name],) * 2, name)
    masks = list(map(high, rows))
    u, v = [windows(m, list(product((0, 1), repeat=3))) for m in masks]
    assert u.total() == v.total() == 1728
    if name == "W73":
        assert u == v and len(u) == 232
        motif = [(0, 0, 0), (2, 0, 0), (1, 1, 0), (1, 1, 1)]
        assert [windows(m, motif)[15] for m in masks] == [64, 68]
        beta = [homology(m, 12) for m in masks]
        assert beta[0].counts == beta[1].counts == (1724, 4992, 4128, 864)
        assert [z.betti for z in beta] == [(1, 80, 75, 0), (1, 77, 72, 0)]
        print("equal 2^3 pattern histograms, occupied bins", len(u))
    else:
        assert u != v
        for m in masks:
            assert len(components(m)) == len(components(set(POINTS) - m)) == 1
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    for name in WORDS:
        rows = verify(name)
        if args.full:
            direct(rows)
