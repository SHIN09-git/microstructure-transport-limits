"""Classify all side-12 triple ambiguities with two prescribed rotations.

Part 1 eliminates 30 difference types using exact phase relations. Part 2
rules out mixed fills in the remaining type by necessary linear conditions
over F_13. No floating point transforms are used.
"""

from collections import Counter
from itertools import product

import numpy as np

from circles import active, values
from fibres import cells, quotients
from fourth import GROUP, Relations, neg
from triple import key, layout, quotient
from voxel_data import small

P = 13
COORD = np.array(GROUP, dtype=np.int64)
BASE = np.array([144, 12, 1], dtype=np.int64)


def symmetric(d, side):
    n = side - 1
    return all(
        d.get((y, z, x)) == d.get((n - x, n - y, z)) == v for (x, y, z), v in d.items()
    )


def forced_one(rel):
    """Membership of a unit vector in the row lattice forces one phase to vanish."""
    for j in range(rel.n):
        row = {j: 1}
        while row:
            i = max(row)
            if i not in rel.pivots:
                break
            r = rel.pivots[i]
            q, h = divmod(row[i], r[i])
            if h:
                break
            for k, v in r.items():
                z = row.get(k, 0) - q * v
                if z:
                    row[k] = z
                else:
                    row.pop(k, None)
        if not row:
            return True
    return False


def differences():
    assert symmetric(small(), 10)
    qs = [q for q in quotients(3) if symmetric(dict(zip(cells(3), q, strict=True)), 3)]
    assert len(qs) == 31 and quotient() in qs
    taps = [[(i, x) for i, x in enumerate(q) if x] for q in qs]
    sets = [set() for _ in qs]
    for k in active():
        for s, v in zip(sets, values(taps, k), strict=True):
            if v is not None:
                s.update((k, neg(k)))
    counts = Counter()
    for q, s in zip(qs, sets, strict=True):
        if q == quotient():
            assert len(s) == 288 and all(sum(p) % 2 for p in s)
            continue
        rel = Relations(s)
        for x, y, z in sorted(s):
            rel.insert(((x, y, z), neg((y, z, x))))
            rel.insert(((x, y, z), neg((-x % 12, -y % 12, z))))
        rel.use_triples(s)
        assert forced_one(rel)
        counts[rel.index()] += 1
    print("excluded by a forced trivial phase", counts)
    assert counts == {2: 28, 4: 2}


def basis():
    """D and the 64 columns for the odd part. Their absolute values parameterize the even part."""
    plus, minus, opposite, reps = layout()
    columns = np.zeros((1728, 64), np.int64)
    pos = {k: (j, 1) for j, k in enumerate(reps)}
    pos.update({opposite[k]: (j, -1) for j, k in enumerate(reps)})
    delta = np.zeros(1728, np.int64)
    for i, p in enumerate(GROUP):
        delta[i] = (plus >> i & 1) - (minus >> i & 1)
        if not delta[i]:
            j, t = pos[key(p)]
            columns[i, j] = t
    # Confirm each column has two transitive rotation orbits interchanged by h.
    unused = set(range(1728))
    while unused:
        a = min(unused)
        stack = [a]
        unused.remove(a)
        for i in stack:
            x, y, z = GROUP[i]
            for pt in ((y, z, x), (11 - x, 11 - y, z)):
                j = (pt[0] * 12 + pt[1]) * 12 + pt[2]
                assert delta[j] == delta[i] and np.array_equal(columns[i], columns[j])
                if j in unused:
                    unused.remove(j)
                    stack.append(j)
        if not delta[a]:
            assert len(stack) == int(np.sum(columns @ columns[a] == 1))
    assert all(
        not np.array_equal(delta[(COORD + t) % 12 @ BASE], delta) for t in COORD[1:]
    )
    shift = (COORD + 6) % 12 @ BASE
    assert np.array_equal(columns[shift], -columns)
    assert np.array_equal(delta[shift], -delta)
    return delta, columns


def echelon(matrix):
    """Independent equivalent rows in reduced form, with pivots."""
    a = matrix % P
    pivots = []
    for j in range(a.shape[1]):
        i = len(pivots)
        nz = np.flatnonzero(a[i:, j])
        if not len(nz):
            continue
        pivots.append(j)
        k = i + nz[0]
        a[[k, i]] = a[[i, k]]
        a[i] = a[i] * pow(int(a[i, j]), -1, P) % P
        idx = np.flatnonzero(a[:, j])
        idx = idx[idx != i]
        a[idx] = (a[idx] - a[idx, j, None] * a[i]) % P
    return a[: len(pivots)], pivots


def possibilities(rules, allowed):
    """Enumerate residues of ternary solutions by assigning free columns."""
    mat, piv = echelon(rules)
    free = sorted(set(range(64)) - set(piv))
    assert len(free) <= 10
    choices = np.array(list(product(*(allowed[j] for j in free))), np.int64)
    out = np.zeros((len(choices), 64), np.int64)
    out[:, free] = choices
    out[:, piv] = (-choices @ mat[:, free].T) % P
    out[out == P - 1] = -1
    ok = np.ones(len(out), bool)
    for j in piv:
        ok &= np.isin(out[:, j], allowed[j])
    return out[ok]


def orbits():
    seen = set()
    for k, p in enumerate(COORD):
        if p.sum() % 2 or k in seen:
            continue
        orbit = {
            int((np.roll(p, i) * r * t % 12) @ BASE)
            for i in range(3)
            for r in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1))
            for t in (1, 5, 7, 11)
        }
        assert seen.isdisjoint(orbit)
        seen.update(orbit)
        yield k, sorted(orbit)
    assert len(seen) == 864


def parts():
    d, b = basis()
    twelfth = np.array([pow(2, i, P) for i in range(12)], np.int64)
    assert len(set(twelfth)) == 12 and (2**4 - 2**2 + 1) % P == 0
    fourier = twelfth[(COORD @ COORD.T) % 12]
    D = fourier @ d % P
    M = fourier @ abs(b) % P
    N = fourier @ b % P
    return D, M, N


def mixed():
    D, M, N = parts()
    idx = np.flatnonzero(D)

    def rules(k):
        # Whenever M(k) != 0 in characteristic zero, the phase relation
        # holds at all algebraic conjugates and rotated frequencies too.
        dst = (COORD[k] - COORD[idx]) % 12 @ BASE
        return N[idx] * D[dst, None] + D[idx, None] * N[dst]

    base = echelon(rules(0))[0]
    blocked = []
    other = []
    for k, orb in orbits():
        if not k:
            continue
        rows = [base] + [rules(int(COORD[k] * t % 12 @ BASE)) for t in (1, 5, 7, 11)]
        r = echelon(np.vstack(rows))[0]
        if len(r) == 64:
            blocked.extend(orb)
        else:
            other.append((orb, r))
    allowed = possibilities(M[blocked], [(-1, 0, 1)] * 64)
    print(
        "even frequencies excluded for nonzero odd fill",
        len(blocked),
        "possible even fills",
        len(allowed),
        flush=True,
    )
    groups = {}
    for m in allowed:
        if not m.any():
            continue
        pat = tuple(j for j, (orb, r) in enumerate(other) if np.any(M[orb] @ m % P))
        groups.setdefault(pat, []).append(m)
    survivors = 0
    for pat, collection in groups.items():
        rows = echelon(np.vstack([base] + [other[j][1] for j in pat]))[0]
        if len(rows) == 64:
            continue
        units = np.eye(64, dtype=np.int64)
        for m in collection:
            system = np.vstack((rows, units[m != 0]))
            odd = possibilities(system, [(0,) if x else (-1, 1) for x in m])
            survivors += len(odd)
    print("nonempty even support patterns", len(groups), "mixed survivors", survivors)
    assert (len(blocked), len(allowed), len(groups), survivors) == (720, 729, 24, 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    differences()
    mixed()
