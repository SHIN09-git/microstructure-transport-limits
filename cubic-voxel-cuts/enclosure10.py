"""Rational bounds on the scalar conductivities and a cover of contrast >= 5."""
from fractions import Fraction as F
from integrate10 import gram
from check10 import verify, DEN

# Nodes, subdivisions per edge, two enclosure pairs in millionths, ratio in 1e-5.
# One micro-unit of extra room for different trial fields on another platform.
TABLE = [
    (2, 12, 688258, 688550, 687866, 688157, 100014),
    (3, 8, 559887, 561206, 558382, 559686, 100035),
    (5, 8, 434995, 437697, 430484, 433072, 100443),
    (10, 8, 310108, 315590, 297995, 302786, 102418),
    (20, 8, 220680, 230258, 197482, 204755, 107778),
    (30, 8, 181029, 193666, 150751, 159540, 113470),
    (50, 8, 142190, 159159, 103647, 114350, 124348),
    (100, 8, 105971, 128768, 58857, 71920, 147348),
    (330, 8, 74529, 104346, 19865, 35601, 209358),
    (1000, 8, 63892, 96590, 6790, 23584, 270935),
]
COVER = [(5, F(11,2)), (6, F(13,2)), (7, F(33,4)), (10, F(29,2)),
         (20, 35), (30, 60), (100, 400)]
MARGIN = F(1, 2000)


def trial(k, c, m, both=True):
    from fields10 import dual, grid, primal
    f = grid(k, m)
    a = f+(1-f)/c
    u = [primal(a)] if both or k == 1 else []
    j = [dual(a)] if both or k == 0 else []
    g = gram(k, m, u, j)
    resistance = potential = None
    if j:
        mean = sum(g[:,0,-1])
        assert mean > 0
        resistance = tuple(t[-1,-1]/mean**2 for t in g)
    if u:
        potential = tuple(t[:2,:2].sum() for t in g)
    return resistance, potential


def lower(r, c):
    return 1/(r[0]+c*r[1])


def upper(p, c):
    return p[0]+p[1]/c


def check():
    lo, up = verify("iso10", 436, 1, 3045)
    assert F(lo[0][0], DEN)-F(up[0][0], 400*DEN) > MARGIN
    pairs = {}
    for c, m, al, au, bl, bu, ratio in TABLE:
        ra, pa = trial(0, c, m)
        rb, pb = trial(1, c, m)
        a0, a1 = lower(ra, c), upper(pa, c)
        b0, b1 = lower(rb, c), upper(pb, c)
        assert F(al, 10**6) < a0 <= a1 < F(au, 10**6)
        assert F(bl, 10**6) < b0 <= b1 < F(bu, 10**6)
        assert a0/b1 > F(ratio, 10**5) > 1
        print(c, "A, B, ratio lower bound:", *(f"{float(w):.9f}"
              for w in (a0, a1, b0, b1, a0/b1)), flush=True)
        pairs[c] = ra, pb
    start = F(5)
    for c, end in COVER:
        if c in pairs:
            ra, pb = pairs[c]
        else:
            ra = trial(0, c, 8, False)[0]
            pb = trial(1, c, 8, False)[1]
        assert start < end and all(v >= 0 for v in ra+pb)
        delta = min(lower(ra, w)-upper(pb, w) for w in (start, end))
        print(start, end, "trial", c, "endpoint gap", float(delta), flush=True)
        assert delta > MARGIN
        start = end
    assert start == 400
    print("Certified K_A-K_B > 1/2000 for 5 <= contrast <= infinity.")


if __name__ == "__main__":
    check()
