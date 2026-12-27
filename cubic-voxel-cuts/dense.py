"""Checks of the entropy inequality, the two-patch orbit and trace factors."""
from fractions import Fraction as F
from itertools import product, permutations
from rays import all_lines, small, DIRECTIONS, plus, scale


def moments():
    # Coefficients in s=p_i-1/4 of p_i(1-p_i)(1-2p_i).
    def multiply(a, b):
        out = [0]*(len(a)+len(b)-1)
        for i, j in product(range(len(a)), range(len(b))):
            out[i+j] += a[i]*b[j]
        return out
    poly = multiply(multiply([F(1, 4), 1], [F(3, 4), -1]), [F(1, 2), -2])
    assert poly == [F(3, 32), F(-1, 8), F(-3, 2), 2]
    assert poly[2]-F(1, 4)*poly[3] == -2
    assert poly[0]-F(1, 32) == F(1, 16)
    for u, v, w in product((0, 1), repeat=3):
        x, y = u-v, u-w
        for m in range(3, 9):
            score = x**(m-1)*y+y**(m-1)*x
            assert score >= x*x*y + y*y*x
    print("Conditional cubic lower bound 1/16. Two orders together give 1/8.")


def images():
    for perm in permutations(range(3)):
        for sign in product((-1, 1), repeat=3):
            yield lambda p: tuple(p[i]*s for i, s in zip(perm, sign))


def pairing():
    # Work in units of n. Each box extends by strictly less than 1 per coordinate.
    c, d = (100, 200, 300), (3, 5, 7)
    points = [apply(p) for apply in images() for p in (c, plus(c, d))]
    assert len(set(points)) == 96
    hits = []
    for x, y in product(points, repeat=2):
        if x != y:
            assert max(abs(a-b) for a, b in zip(x, y)) >= 7
        if max(abs(a+r-b) for a, r, b in zip(x, d, y)) < 2:
            hits.append((x, y))
    assert set(hits) == {(c, plus(c, d)), (scale(-1, plus(c, d)), scale(-1, c))}
    assert max(abs(t) for p in points for t in p) < 308
    for m in range(3, 9):
        assert (-2)**(m-1)+2 != 0
    print("96 oriented boxes. Exactly two candidate pairs at the chosen shift.")


def example():
    # Small sparse check with the 13 projection directions.
    # Choose two signed switches sharing exactly one endpoint with sign +1.
    x = small()
    sign = x[max(x)]
    x = {p: val*sign for p, val in x.items()}
    displacement = plus(max(x), scale(-1, min(x)))
    y = {plus(p, displacement): val*x[min(x)] for p, val in x.items()}
    assert x.keys() & y.keys() == {max(x)}
    low = tuple(map(min, zip(*list(x)+list(y))))
    x = {plus(p, scale(-1, low)): v for p, v in x.items()}
    y = {plus(p, scale(-1, low)): v for p, v in y.items()}
    idx = x.keys() | y.keys()
    U = {p: int(x.get(p) == 1 or y.get(p) == 1) for p in idx}
    V = {p: U[p]-x.get(p, 0) for p in idx}
    W = {p: U[p]-y.get(p, 0) for p in idx}
    assert set(V.values()) == set(W.values()) == {0, 1}
    all_lines(x, DIRECTIONS)
    all_lines(y, DIRECTIONS)
    n = 1+max(max(p) for p in idx)
    c, d = scale(n, (100, 200, 300)), scale(n, (3, 5, 7))
    joint = {}
    for apply in images():
        for base, group in ((c, x), (plus(c, d), y)):
            for u, v in group.items():
                site = apply(plus(base, u))
                assert site not in joint
                joint[site] = v
    all_lines(joint, DIRECTIONS)
    for r in range(3, 9):
        assert sum(v**(r-1)*joint.get(plus(p, d), 0) for p, v in joint.items()) == 2
    print("Unwrapped example", n, "per box,", len(joint), "nonzeros, all 13 projections checked.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    moments()
    pairing()
    example()
