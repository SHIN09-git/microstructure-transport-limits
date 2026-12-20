from fractions import Fraction as Q
from functools import reduce
from math import prod, lcm
def test(m,R):
    # n=m+4 nodes. The first n-1 are smaller than or equal to 1.
    x=tuple(Q(j,m+3) for j in range(1,m+4))+(Q(R),)
    w=tuple(a**m/prod(a-b for j,b in enumerate(x) if i!=j)
            for i,a in enumerate(x))
    c=lcm(*(u.denominator for u in w))
    counts=tuple(int(c*u) for u in w)
    assert all(sum(n*a**k for n,a in zip(counts,x))==0 for k in range(-m,3))
    assert counts[-1]>0
    def moments(k):
        return tuple(sum(abs(n)*a**k for n,a in zip(counts,x) if side*n>0)
                     for side in (1,-1))
    area0,area1=moments(2)
    p0,p1=moments(4)
    assert area0==area1 and p0>p1
    base_r=area1/moments(1)[1]
    # Matching true area and fraction imply a shared harmonic hydraulic radius.
    assert (p0/p1) <= (Q(R)/base_r)**2
    return p0/p1
for m in (0,2,5,9):
    for R in (16,256,2**16):
        q=test(m,R)
        print(f"m={m}, R={R}: certified ratio > {q.numerator//q.denominator}")
