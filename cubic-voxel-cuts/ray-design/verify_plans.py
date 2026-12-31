"""Check the exported coordinate plans from 59 explicit translated pairs.

No reconstruction modules or catalogue generators are imported. The fact
that 59 supports exhaust the possible ambiguities is proved separately.
"""

from argparse import ArgumentParser
from csv import reader, writer
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PTS = list(product(range(12), repeat=3))


def load(name):
    with (ROOT / name).open("r", encoding="utf-8-sig", newline="") as file:
        return list(reader(file))


def witness_sets():
    table = load("平移样品.csv")
    assert table[0] == ["x", "y", "z"] + [
        f"p{i:02}_{k}" for i in range(59) for k in "AB"
    ]
    pairs = {}
    for p, row in zip(PTS, table[1:], strict=True):
        assert (
            tuple(map(int, row[:3])) == p
            and len(row) == 121
            and set(row[3:]) <= {"0", "1"}
        )
        pairs[p] = bytes(map(int, row[3:]))
    shifts = load("平移向量.csv")
    assert len(shifts) == 60
    diffs = []
    for i, row in enumerate(shifts[1:]):
        j, dx, dy, dz, size, *q = map(int, row)
        assert j == i and len(q) == 27
        delta = {}
        for p in PTS:
            x, y, z = p
            v = pairs[p][2 * i + 1]
            assert v == pairs[(x + dx) % 12, (y + dy) % 12, (z + dz) % 12][2 * i]
            if v != pairs[p][2 * i]:
                delta[p] = 2 * v - 1
        assert len(delta) == size
        # Cross product indexes each infinite lattice line with fixed direction.
        for a, b, c in product(range(-1, 2), repeat=3):
            if (a, b, c) <= (0, 0, 0):
                continue
            sums = {}
            for (x, y, z), v in delta.items():
                k = (y * c - z * b, z * a - x * c, x * b - y * a)
                sums[k] = sums.get(k, 0) + v
            assert not any(sums.values())
        diffs.append(frozenset(delta))
    assert len(set(diffs)) == 59
    site_rows = load("probe-sites.csv")
    single = {tuple(map(int, r[:3])) for r in site_rows[1:]}
    assert len(single) == 288 and single in diffs
    print(
        "59 translated pairs, 118 masks, equal finite projections and distinct difference supports"
    )
    return diffs


def costs(diffs, surface):
    # Integer weights in section 3 of readout.md.
    groups = [
        {1, 2, 4, 7, 12, 25, 37, 39},
        {0, 3, 5, 6, 19, 22, 29, 47},
        {41},
        {55},
        {58},
    ]
    coeffs = (
        [(4, 0, 0, 0, 8), (4, 8, 0, 0, 0)]
        if surface
        else [
            (1, 2, 2, 2, 0),
            (2, 2, 0, 2, 0),
            (2, 2, 0, 2, 4),
            (2, 4, 0, 0, 4),
            (4, 4, 0, 0, 4),
            (4, 8, 0, 0, 0),
        ]
    )
    for co in coeffs:
        weights = {i: w for g, w in zip(groups, co, strict=True) for i in g}
        score = {p: 0 for p in PTS if not surface or 0 in p or 11 in p}
        for i, w in weights.items():
            for p in diffs[i]:
                if p in score:
                    score[p] += w
        yield sum(weights.values()), sum(max(v - 8, 0) for v in score.values())


def audit(write=False):
    diffs = witness_sets()
    bounds = {k: list(costs(diffs, k == "外表层")) for k in ("全盒", "外表层")}
    coords = load("测点方案.csv")
    plans = load("方案索引.csv")
    output = [
        ["范围", "所需距离d", "最少格数", "实际最小距离", "最坏样品对数"]
        + [f"p{i:02}" for i in range(59)]
    ]
    expected = [
        (scope, d)
        for scope, n in (("全盒", 192), ("外表层", 36))
        for d in range(1, n + 1)
    ]
    cursor = 2
    for row, (scope, d) in zip(plans[1:], expected, strict=True):
        assert row[0] == scope
        dist, count, errors, missing, first, last = map(int, row[1:])
        assert (dist, errors, missing, first, last) == (
            d,
            (d - 1) // 2,
            d - 1,
            cursor,
            cursor + count - 1,
        )
        cursor += count
        locations = set()
        for n, line in enumerate(coords[first - 1 : last], 1):
            assert line[:4] == [scope, str(d), str(count), str(n)]
            p = tuple(map(int, line[4:]))
            assert len(p) == 3 and all(0 <= x < 12 for x in p)
            if scope == "外表层":
                assert 0 in p or 11 in p
            locations.add(p)
        assert len(locations) == count
        margins = [len(locations & r) for r in diffs]
        assert min(margins) >= d
        assert count == max((w * d - c + 7) // 8 for w, c in bounds[scope])
        output.append(
            [scope, d, count, min(margins), margins.count(min(margins)), *margins]
        )
    assert len(coords) == cursor - 1 and len(output) == 229
    name = "逐对核验.csv"
    if write:
        with (ROOT / name).open("w", encoding="utf-8-sig", newline="") as file:
            writer(file).writerows(output)
    assert load(name) == [list(map(str, r)) for r in output]
    print(
        "228 plans,",
        len(coords) - 1,
        "coordinates,",
        228 * 59,
        "distances; all meet their integer lower bounds",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    audit(parser.parse_args().write)
