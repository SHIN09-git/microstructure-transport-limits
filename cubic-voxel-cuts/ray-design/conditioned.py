"""Lower bound for four indistinguishable arrays. No LP or floating point."""

import json
from collections import Counter
from pathlib import Path

from fibres import cells, specimens
from same_pairs import automorphisms, members, read_data, shifted


def bound(cert):
    n = 12
    group = specimens(n, read_data(n)[20]["q"][1:])
    assert len(group) == 4 and all(a.bit_count() == 288 for a in group)
    free = set(range(n**3)).difference(*(members(row) for row in group))
    permutations = automorphisms(n, group)
    assert len(free) == 1152 and len(permutations) == 24
    # All images of a feasible common fill are feasible and have the same volume.
    # Use orbit keys for its one- and two-site probabilities.
    rows = [[a >> i & 1 for i in range(n**3)] for a in group]
    pts = cells(n)
    price = cert["price"]
    assert type(price) is int and price > 0
    single = {i: min(h[i] for h in permutations) for i in free}
    rem = Counter(single.values())
    for i in rem:
        rem[i] *= price
    base = 288 * price

    def sum_rows(terms):
        z = [0] * (n**3)
        b = 0
        for i, t, w in terms:
            assert all(type(v) is int for v in (i, t, w))
            assert 0 < i < len(rows) and 0 <= t < n**3
            a, v = rows[0], rows[i]
            for p, r in enumerate(shifted(n, pts, t)):
                b += w * (a[p] * a[r] - v[p] * v[r])
                z[p] += w * (v[r] - a[r])
                z[r] += w * (v[p] - a[p])
        return z, b

    z, b = sum_rows(cert["plain"])
    base += b
    for i in free:
        rem[single[i]] -= z[i]

    for item in cert["when"]:
        p = item["pivot"]
        assert p in free
        u = single[p]
        joint = {
            j: min((min(h[p], h[j]), max(h[p], h[j])) for h in permutations)
            for j in free
        }
        joint[p] = u
        z, b = sum_rows(item["terms"])
        # Multiplication by the pivot turns the RHS into b*X_p.
        rem[u] += b
        for j in free:
            rem[joint[j]] -= z[j]
        for j, r, s, h in item["bounds"]:
            assert j in free and all(type(v) is int and v >= 0 for v in (r, s, h))
            # Subtract r(X_j-Y_pj)+s(X_p-Y_pj)+h(1-X_j-X_p+Y_pj).
            rem[joint[j]] += r + s - h
            rem[single[j]] += h - r
            rem[u] += h - s
            base -= h
    return base + sum(min(0, z) for z in rem.values()), price


def verify():
    cert = json.loads(Path(__file__).with_suffix(".json").read_text(encoding="ascii"))
    v, d = bound(cert)
    assert v > 363 * d
    print("Type 20, volume >=", v, "/", d, "so at least", (v + d - 1) // d)
    return (v + d - 1) // d


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
