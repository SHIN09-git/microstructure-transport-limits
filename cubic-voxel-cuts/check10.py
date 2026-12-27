"""Integer replay on 10-cubed cells. No sparse solver or numerical libraries."""
from collections import Counter
from itertools import product, permutations
import gzip
from pathlib import Path
from rays import DIRECTIONS, small, all_lines

HERE = Path(__file__).resolve().parent
S = 65536
VOL = 1000
DEN = 48*VOL*S*S
CELL = list(product(range(10), repeat=3))
STEP = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]


def index(p):
    x, y, z = p
    return 100*x+10*y+z


def material(tag):
    lines = (HERE/(tag+".mask")).read_text(encoding="ascii").splitlines()
    assert len(lines) == 100 and all(len(s) == 10 and set(s) <= set("01") for s in lines)
    common = {p for p, b in zip(CELL, "".join(lines)) if b == "1"}
    f = small()
    assert common.isdisjoint(f)
    a = common | {p for p, v in f.items() if v == 1}
    b = common | {p for p, v in f.items() if v == -1}
    return a, b


def observations(a, b):
    assert len(a) == len(b)
    assert len(a ^ b) == 192
    all_lines({p: int(p in a)-int(p in b) for p in CELL}, DIRECTIONS)

    def pairs(mask):
        return Counter(((x-u) % 10, (y-v) % 10, (z-w) % 10)
                       for x, y, z in mask for u, v, w in mask)
    assert pairs(a) == pairs(b)


def read_fields(tag):
    with gzip.open(HERE/(tag+".txt.gz"), "rt", encoding="ascii") as file:
        title, d = file.readline().split()
        d = int(d)
        assert title == "flow" and d in (1, 3)
        flux = {}
        for line in file:
            if line.strip() == "potential":
                break
            i, j, *row = map(int, line.split())
            assert 0 <= i < VOL and 0 <= j < 3 and len(row) == d
            assert (CELL[i], j) not in flux
            flux[CELL[i], j] = tuple(row)
        else:
            raise ValueError("Missing potentials")
        nodes = [p for p in product(range(20), repeat=3) if any(v % 2 for v in p)]
        values = [tuple(map(int, line.split())) for line in file]
        assert len(values) == len(nodes) and all(len(t) == d for t in values)
        return d, flux, dict(zip(nodes, values))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def matrix(d):
    return [[0]*d for _ in range(d)]


def lower(a, d, flux):
    lo = matrix(d)
    zero = (0,)*d
    for p in CELL:
        net = [0]*d
        for j in range(3):
            prev = tuple((x-y) % 10 for x, y in zip(p, STEP[j]))
            l, r = flux.get((prev, j), zero), flux.get((p, j), zero)
            if p not in a:
                assert l == r == zero
            for k in range(d):
                net[k] += r[k]-l[k]
                if j < d:
                    lo[j][k] += 48*S*r[k]
                    lo[k][j] += 48*S*r[k]
                for t in range(d):
                    lo[k][t] -= 8*(2*l[k]*l[t]+l[k]*r[t]+r[k]*l[t]+2*r[k]*r[t])
        assert not any(net)
    return lo


def upper(b, d, potentials):
    def read(p):
        val = potentials[tuple(k % 20 for k in p)]
        return tuple(v+S//2*p[i] for i, v in enumerate(val))

    up = matrix(d)
    count = 0
    for p in CELL:
        c = tuple(2*i+1 for i in p)
        uc = read(c)
        for signs in product((-1, 1), repeat=3):
            vertex = tuple(i+t for i, t in zip(c, signs))
            for i, j, k in permutations(range(3)):
                mid = list(vertex)
                mid[i] = c[i]
                ue = read(mid)
                mid[j] = c[j]
                uf = read(mid)
                x, y = sub(uf, ue), sub(uc, uf)
                if p in b:
                    assert not any(x) and not any(y)
                else:
                    for r, s in product(range(d), repeat=2):
                        up[r][s] += 18*x[r]*x[s]+14*y[r]*y[s]+3*(x[r]*y[s]+y[r]*x[s])
                count += 1
    assert count == 48000
    return up


def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]])
               for i, x in enumerate(M[0]))


def positive(M):
    assert all(M[i][j] == M[j][i] for i, j in product(range(len(M)), repeat=2))
    return all(det([r[:k] for r in M[:k]]) > 0 for k in range(1, len(M)+1))


def gap(lo, up, ratio):
    return [[1000000*x-ratio*y for x, y in zip(l, u)] for l, u in zip(lo, up)]


def scalar_symmetry(mask):
    # Even coordinate sign changes force off-diagonal zero. A cyclic permutation
    # equates all three diagonal entries. The cut specimen has the same symmetries.
    for x, y, z in mask:
        assert (9-x, 9-y, z) in mask and (y, z, x) in mask


def verify(tag, volume, dim, bound):
    a, b = material(tag)
    observations(a, b)
    if tag == 'iso10':
        scalar_symmetry(a)
        scalar_symmetry(b)
    d, flux, phi = read_fields(tag)
    assert len(a) == volume and d == dim
    lo = lower(a, d, flux)
    up = upper(b, d, phi)
    assert positive(lo) and positive(up)
    assert positive(gap(lo, up, bound))
    assert not positive(gap(lo, up, bound+1))
    print(tag, "high voxels", volume, "all 13 unwrapped projections and 1000 pair counts match.")
    print("L numerator", lo, "U numerator", up, "denominator", DEN)
    print("Strict ratio at contrast 10^6 exceeds", bound, "with", d, "test column(s).")
    return lo, up


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    verify("iso10", 436, 1, 3045)
    verify("all10", 340, 3, 224)
    verify("half10", 500, 1, 1715)
