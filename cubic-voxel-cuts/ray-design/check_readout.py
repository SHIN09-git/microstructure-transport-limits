"""Sharp bounds for phase-label probes, including one fixed surface and slice designs."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from itertools import combinations, product
from pathlib import Path

from fourth import GROUP
from local_windows import pair
from readout import (
    BATCH,
    COMPACT,
    SINGLE,
    SURFACE,
    after_data,
    fixed,
    identify,
    index,
    layer,
    plans,
    sequence,
    sites,
    surface,
    word,
)
from triple import quotient
from triple_size import (
    construct,
    delta,
    exceptions,
    rotate,
    shifted,
    spectral_types,
    surviving,
    translations,
)

# Entries refer to the 59 lexicographically sorted legal translation differences.
WEIGHT2 = (0, 3, 5, 6, 19, 22, 29, 41, 47, 55)
WEIGHT1 = (1, 2, 4, 7, 12, 25, 37, 39)
CERT = Path(__file__).with_name("probe-sites.csv")


def mask(points):
    return sum(1 << index(p) for p in set(points))


def weights(rows, points, w):
    return max(sum(z for j, z in w.items() if rows[j] >> index(p) & 1) for p in points)


def minimum(rows, points):
    m = mask(points)
    assert m.bit_count() == len(points)
    return min((r & m).bit_count() for r in rows)


def coverage(rows):
    w = {**dict.fromkeys(WEIGHT1, 1), **dict.fromkeys(WEIGHT2, 2)}
    assert sum(w.values()) == 28 and weights(rows, GROUP, w) == 8
    sw = {**dict.fromkeys(WEIGHT1, 1), 58: 2}
    boundary = [p for p in GROUP if min(min(p), 11 - max(p)) == 0]
    assert sum(sw.values()) == 10 and weights(rows, boundary, sw) == 2
    assert (
        set(SURFACE) <= set(boundary)
        and len(SURFACE) == 5
        and minimum(rows, SURFACE) == 1
    )
    assert len(COMPACT) == 4 and minimum(rows, COMPACT) == 1
    assert len(set(sequence())) == 168 and tuple(sequence())[:7] == BATCH
    for d in range(1, 49):
        sample = fixed((d - 1) // 2, (d - 1) % 2)
        assert len(sample) == (7 * d + 1) // 2 and minimum(rows, sample) == d
    print(
        "unrestricted and boundary weights verified, all 48 nested prescriptions attain the bound"
    )


def full_range(rows):
    # Aggregate the 59 coverage inequalities, then pay for any site score over 8.
    first = {**dict.fromkeys(WEIGHT1, 1), **dict.fromkeys(WEIGHT2, 2)}
    A = WEIGHT1
    B = tuple(i for i in WEIGHT2 if i not in (41, 55))

    def rule(a, b, u=0, v=0):
        return {**dict.fromkeys(A, a), **dict.fromkeys(B, b), 55: u, 58: v}

    for edge in (False, True):
        available = [p for p in GROUP if not edge or min(min(p), 11 - max(p)) == 0]
        weights = (
            [rule(4, 0, 0, 8), rule(4, 8)]
            if edge
            else [
                first,
                rule(2, 2, 2),
                rule(2, 2, 2, 4),
                rule(2, 4, 0, 4),
                rule(4, 4, 0, 4),
                rule(4, 8),
            ]
        )
        bounds = []
        for w in weights:
            cost = sum(
                max(0, sum(a for i, a in w.items() if rows[i] >> index(p) & 1) - 8)
                for p in available
            )
            assert cost % 8 == 0
            bounds.append((sum(w.values()), cost // 8))
        assert bounds == (
            [(40, 0), (96, 240)]
            if edge
            else [(28, 0), (34, 60), (38, 108), (52, 348), (68, 672), (96, 1296)]
        )
        max_d = 36 if edge else 192
        assert minimum(rows, available) == max_d
        for d in range(1, max_d + 1):
            z = (surface if edge else fixed)(missing=d - 1)
            assert not mask(z) & ~mask(available) and minimum(rows, z) >= d
            assert len(z) == max((a * d + 7) // 8 - b for a, b in bounds)
        print(
            "surface" if edge else "whole box",
            "verified all distances through",
            max_d,
            "integer lower bounds",
            bounds,
        )
    assert len(plans()) == 179


def can_cover(rows, available, k):
    """Try all ways to hit one currently uncovered difference."""
    if not rows:
        return True
    if k == 0:
        return False
    branch = min((r & available for r in rows), key=int.bit_count)
    while branch:
        p = branch & -branch
        branch -= p
        available -= p
        if can_cover([r for r in rows if not r & p], available, k - 1):
            return True
    return False


def layers(rows):
    counts = []
    for x in range(12):
        available = mask(p for p in GROUP if p[0] == x)
        if x in (0, 11):
            assert sum(not r & available for r in rows) == 8
            counts.append(None)
        else:
            points = layer(x)
            assert minimum(rows, points) == 1 and not mask(points) & ~available
            assert not can_cover(rows, available, len(points) - 1)
            counts.append(len(points))
    print("one plane perpendicular to x:", counts)


def diameter2(p, q):
    return sum((a - b) ** 2 for a, b in zip(p, q, strict=True))


def compact(rows, stencil):
    assert max(diameter2(p, q) for p, q in combinations(COMPACT, 2)) == 29
    steps = [
        p for p in product(range(-5, 6), repeat=3) if 0 < sum(a * a for a in p) <= 28
    ]

    @cache
    def near(t):
        p = GROUP[t.bit_length() - 1]

        def translated():
            for v in steps:
                y = tuple(a + b for a, b in zip(p, v, strict=True))
                if min(y) >= 0 and max(y) < 12:
                    yield y

        return mask(translated())

    def search(uncovered, allowed, left):
        if not uncovered:
            return True
        if left == 1:
            for row in uncovered:
                allowed &= row
                if not allowed:
                    return False
            return True
        branch = min((r & allowed for r in uncovered), key=int.bit_count)
        while branch:
            t = branch & -branch
            branch -= t
            allowed -= t
            if search([r for r in uncovered if not r & t], allowed & near(t), left - 1):
                return True
        return False

    # No symmetry assumption. Every solution has a point on the nominated support.
    for p in sites(stencil):
        x = 1 << index(p)
        assert not search([r for r in rows if not r & x], near(x), 3)
    print(
        "diameter squared 29 attained, 28 excluded for all",
        stencil.bit_count(),
        "start sites",
    )


def decoder(rows):
    examples = Counter()
    for choices in rows:
        for errors, missing in (
            (0, 0),
            (0, 1),
            (1, 0),
            (1, 1),
            (2, 3),
            (23, 1),
            (29, 1),
            (30, 0),
            (95, 1),
        ):
            d = 2 * errors + missing + 1
            for pts in (fixed(errors, missing), after_data(choices, errors, missing)):
                for i, b in enumerate(choices):
                    s = word(b, pts)
                    noise = (
                        "?" * missing
                        + "".join(
                            str(1 - int(x)) for x in s[missing : missing + errors]
                        )
                        + s[missing + errors :]
                    )
                    assert identify(choices, pts, noise, errors) == i
                    examples[len(choices)] += 1
            assert len(after_data(choices, errors, missing)) == (
                d if len(choices) == 2 else max((3 * d + 1) // 2, 2 * d - 30)
            )
    print("decoding exercises by candidate count", examples)


def catalogue(write=False):
    by = spectral_types()
    feasible, _ = translations(by)
    words = sorted(feasible)
    assert quotient() in words
    rows = [mask(p for p, v in zip(GROUP, delta(q), strict=True) if v) for q in words]
    assert len(rows) == len(set(rows)) == 59 and min(r.bit_count() for r in rows) == 192
    stencil = rows[words.index(quotient())]
    assert mask([SINGLE]) & stencil
    csv = "x,y,z,sign\n" + "".join(
        f"{x},{y},{z},{v}\n"
        for (x, y, z), v in zip(GROUP, delta(quotient()), strict=True)
        if v
    )
    if write:
        CERT.write_text(csv, encoding="ascii", newline="\n")
    assert CERT.read_text("ascii") == csv
    coverage(rows)
    full_range(rows)
    layers(rows)
    compact(rows, stencil)
    triples = surviving(exceptions(by), feasible)
    controls = [pair()]
    for (a, b), t in triples.items():
        A, _ = construct(delta(a), t)
        perm = shifted(12, GROUP, GROUP.index(t))
        B = rotate(A, perm)
        C = rotate(B, perm)
        assert ((A ^ B).bit_count(), (B ^ C).bit_count(), (A ^ C).bit_count()) == (
            192,
            192,
            324,
        )
        controls.append((A, B, C))
    decoder(controls)
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    catalogue(parser.parse_args().write)
