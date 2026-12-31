"""Enumerate all side-11 minimizers for one triangle orientation, by exact elimination."""

from collections import Counter

from fibres import index
from finite_min import CERT, rows, triangle
from finite_pairs import POINTS, N, shifts, winding_rank
from four_paths import components
from voxel_data import small


def branches():
    """At volume 252 the total integer slack in the triangle inequality is one."""
    assert triangle() == -6
    table = rows(3)
    prices = dict(CERT["triangle"])
    assert len(prices) == len(CERT["triangle"])
    for j, (row, l, h) in enumerate(table):
        if l == h or abs(prices.get(j, 0)) != 1:
            continue
        data = []
        for i, (r, a, b) in enumerate(table):
            w = prices.get(i, 0)
            if w:
                t = b if w > 0 else a
                if i == j:
                    t -= w
                assert a <= t <= b
                a = b = t
            data.append((dict(Counter(r)), a, b))
        yield j, data


def elimination(data):
    """Each pivot is +/- 1, so back substitution preserves integrality."""
    history = []
    checks = []
    while True:
        candidates = [
            (len(row), max(map(abs, row.values())), i)
            for i, (row, _, width) in enumerate(data)
            if row and width == 0 and any(abs(c) == 1 for c in row.values())
        ]
        if not candidates:
            return history, data, checks
        count = Counter(i for row, _, _ in data for i in row)
        _, _, k = min(candidates)
        row, b, _ = data.pop(k)
        j = min((t for t, c in row.items() if abs(c) == 1), key=lambda i: count[i])
        sign = row.pop(j)
        history.append((j, sign, b, row))
        keep = []
        for t, l, width in data:
            u = sign * t.pop(j, 0)
            if u:
                for i, c in row.items():
                    t[i] = t.get(i, 0) - u * c
                    if not t[i]:
                        del t[i]
            if not t:
                checks.append((l - u * b, width))
            else:
                keep.append((t, l - u * b, width))
        data = keep


def eliminate(data):
    pivots, rest, checks = elimination([(t, l, h - l) for t, l, h in data])
    if all(-width <= b <= 0 for b, width in checks):
        return pivots, [(t, l, l + w) for t, l, w in rest]
    return None


def options(data):
    """Branch on variables constrained by single-variable rows. Skip no integer."""
    if not data:
        yield {}
        return
    domain = {}
    for row, a, b in data:
        if len(row) != 1:
            continue
        i, c = next(iter(row.items()))
        if c < 0:
            c = -c
            a, b = -b, -a
        l, h = -((-a) // c), b // c
        if i in domain:
            l = max(l, domain[i][0])
            h = min(h, domain[i][1])
        if l > h:
            return
        domain[i] = l, h
    assert domain
    fixed = {i: l for i, (l, h) in domain.items() if l == h}
    if fixed:
        choices = [fixed]
    else:
        count = Counter(i for row, _, _ in data for i in row)
        i = max(domain, key=lambda t: count[t])
        l, h = domain[i]
        choices = [{i: v} for v in range(l, h + 1)]
    for chosen in choices:
        rest = []
        for row, a, b in data:
            u = sum(c * chosen[i] for i, c in row.items() if i in chosen)
            r = {i: c for i, c in row.items() if i not in chosen}
            if r:
                rest.append((r, a - u, b - u))
            elif not a <= u <= b:
                break
        else:
            for tail in options(rest):
                yield {**chosen, **tail}


def solutions(data):
    reduced = eliminate(data)
    if reduced is None:
        return
    pivots, rest = reduced
    for z in options(rest):
        for i, s, b, row in reversed(pivots):
            z[i] = s * (b - sum(c * z[j] for j, c in row.items()))
        assert len(z) == 500 and sum(z.values()) == -6
        yield tuple(z[i] for i in range(500))


def verify():
    table = rows(3)
    sample = []
    for sign in (1, -1):
        sample.append(
            [
                index(tuple(x + y for x, y in zip(p, q, strict=True)), N)
                for p, t in small().items()
                if t == sign
                for q in shifts(3)
            ]
        )
    by_case = {}
    histogram = Counter()
    for j, data in branches():
        count = 0
        for z in solutions(data):
            correction = [sum(z[i] for i in row) for row, _, _ in table]
            pair = []
            for base in sample:
                x = correction.copy()
                for i in base:
                    x[i] += 1
                assert set(x) == {0, 1} and sum(x) == 252
                mask = {p for p, t in zip(POINTS, x, strict=True) if t}
                pair.append(winding_rank(components(mask, n=N)))
            histogram[tuple(pair)] += 1
            count += 1
        by_case[j] = count
    print("slack positions", by_case)
    print("ordered rank pairs", sorted(histogram.items()))
    assert len(by_case) == 10
    assert {j: c for j, c in by_case.items() if c} == {794: 729, 818: 729, 1038: 729}
    assert sum(histogram.values()) == 2187
    assert [[histogram[i, j] for j in range(3)] for i in range(3)] == [
        [6, 159, 150],
        [159, 429, 354],
        [150, 354, 426],
    ]
    assert 8 * sum(histogram.values()) == 17496
    assert 8 * sum(v for (i, j), v in histogram.items() if i != j) == 10608
    return histogram


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
