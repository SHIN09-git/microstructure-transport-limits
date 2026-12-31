"""Fixed supplement to the full periodic triple table on 12^3.

Input: 256 zero-sum frequency quadruples. Check a lattice index and extension
of the resulting translation phase. No numeric Fourier or lattice library.
"""

from collections import Counter
from math import prod
from pathlib import Path

from circles import active, values
from fibres import quotients
from four_paths import POINTS as GROUP

ZERO = (0, 0, 0)
UNITS = (1, 5, 7, 11)


def minus(p, q):
    return (p[0] - q[0]) % 12, (p[1] - q[1]) % 12, (p[2] - q[2]) % 12


def neg(p):
    return minus(ZERO, p)


def conjugate(term, m):
    return tuple(sorted(tuple(t * m % 12 for t in k) for k in term))


def measurements():
    rows = Path(__file__).with_name("quartics.txt").read_text("ascii").splitlines()
    original = []
    for line in rows:
        indices = list(map(int, line.split()))
        assert len(indices) == 4 and all(0 < i < 1728 for i in indices)
        term = tuple(GROUP[i] for i in indices)
        assert not any(sum(a) % 12 for a in zip(*term, strict=True))
        assert term == min(conjugate(term, m) for m in UNITS)
        original.append(term)
    assert len(original) == len(set(original)) == 256
    return original


def minimal_sets():
    # The nonzero-frequency set of D=FQ. Detect zeros in Z[sqrt(3), i].
    qs = [[(i, a) for i, a in enumerate(q) if a] for q in quotients(3)]
    sets = [set() for _ in qs]
    for t in active():
        for s, v in zip(sets, values(qs, t), strict=True):
            if v is not None:
                s.update((t, neg(t)))
    distinct = set(map(frozenset, sets))
    keep = []
    for s in sorted(distinct, key=lambda a: (len(a), sorted(a))):
        if not any(t <= s for t in keep):
            keep.append(s)
    assert (len(qs), len(distinct), len(keep)) == (1223, 257, 87)
    assert all(any(t <= s for t in keep) for s in sets)
    return keep


class Relations:
    """Integer equations for phases modulo one. Each pivot has positive sign."""

    def __init__(self, s):
        pts = sorted(x for x in s if x < neg(x))
        self.keys = {x: (i, 1) for i, x in enumerate(pts)}
        self.keys.update({neg(x): (i, -1) for i, x in enumerate(pts)})
        assert set(self.keys) == s and 2 * len(pts) == len(s)
        self.n = len(pts)
        self.pivots = {}

    def index(self):
        if len(self.pivots) != self.n:
            return None
        return prod(v[j] for j, v in self.pivots.items())

    def insert(self, points):
        # Each term is one equation sum theta(k) = 0 mod 1.
        row = Counter()
        for p in points:
            j, w = self.keys[p]
            row[j] += w
        row = {i: v for i, v in row.items() if v}
        while row:
            j = max(row)
            if j not in self.pivots:
                if row[j] < 0:
                    row = {i: -v for i, v in row.items()}
                self.pivots[j] = row
                return
            prev = self.pivots[j]
            q, r = divmod(row[j], prev[j])
            for i, v in prev.items():
                a = row.get(i, 0) - q * v
                if a:
                    row[i] = a
                else:
                    row.pop(i, None)
            assert row.get(j, 0) == r
            if r:
                # Keep the smaller positive pivot, reinsert the old row.
                self.pivots[j], row = row, prev

    def use_triples(self, s):
        pts = sorted(s)
        for i, x in enumerate(pts):
            if x > neg(x):
                continue
            for y in pts[i:]:
                z = minus(neg(x), y)
                if z in s and y <= z:
                    self.insert((x, y, z))
            if self.index() == 1728:
                return


def certify(s, terms):
    # S is sign symmetric, so S-S = S+S.
    two = {minus(p, q) for p in s for q in s}
    known = s | two | {ZERO}
    rel = Relations(s)
    rel.use_triples(s)
    complete = rel.index() == 1728
    exterior = set()
    for term in terms:
        outside = [k for k in term if k not in s]
        if not outside and rel.index() != 1728:
            rel.insert(term)
        elif len(outside) == 1:
            exterior.add(outside[0])
    assert rel.index() == 1728
    # In addition to phase extension, this shows that S generates the group:
    # for every k in exterior, -k is a sum of three members of S.
    assert known | exterior == set(GROUP)
    return complete, 1728 - len(known)


def verify():
    rows = measurements()
    terms = sorted({conjugate(t, m) for t in rows for m in UNITS})
    profile = Counter(certify(s, terms) for s in minimal_sets())
    assert len(terms) == 1024
    assert profile == {
        (True, 0): 78,
        (False, 0): 1,
        (False, 8): 6,
        (False, 18): 1,
        (False, 576): 1,
    }
    print(len(rows), "input products,", len(terms), "with algebraic conjugates")
    print("triple index already exact, number of exterior points:", profile)
    print("all 87 indices equal 1728; all extensions cover the full frequency group")
    return profile


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    verify()
