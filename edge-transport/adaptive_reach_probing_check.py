"""Periodic slab benchmark: exact center-label simulation, symmetry in y."""
from fractions import Fraction as F

rho = F(1, 4)
bounds = (F(1, 7), F(9, 14))
n = 512
assert 64**2*2 <= (rho*n)**2
active=set(range(n))
actual=0
retained_high=F(0)
assert bounds[1]-bounds[0]==2*rho
def label(i,n): return bounds[0] < F(2*i+1,2*n) < bounds[1]
def expanded(c,n):
    # 5 sqrt(2) grid spacings reaches exactly seven integer shifts
    return {(i+s)%n for i in c for s in range(-7,8)}
for j in range(6):
    raw = {i:label(i,n) for i in active}
    candidate = {i for i,v in raw.items()
                 if any(raw.get((i+s)%n,v)!=v for s in range(-7,8))}
    marked = expanded(candidate,n)&active
    boundary_cols = {int(b*n) for b in bounds}
    assert boundary_cols <= marked
    actual += len(active)*n
    # t=11 sqrt(2)/n; displacement checked in integer squared-distance units.
    for i in marked:
        x=F(2*i+1,2)
        dist=min(abs(x-n*b+k*n) for b in bounds for k in (-1,0,1))
        assert (dist+F(1,2))**2 < 242
    print(n, "queried", len(active)*n, "unresolved",len(marked)*n,
          "whole-grid cumulative ratio", float(F(actual,n*n)))
    retained_high += F(sum(raw[i] for i in active-marked), n)
    lower,upper=retained_high,retained_high+F(len(marked),n)
    assert lower <= F(1,2) <= upper
    active={2*i+s for i in marked for s in (0,1)}
    n*=2

eta=F(1,10**6)
def H(p): return 1/(p+(1-p)/eta)
def A(p): return p+(1-p)*eta
print("final high fractions",lower,upper)
assert max(H(upper)/H(lower), A(upper)/A(lower)) < F(1007,1000)
print("x and y model interval factors, rounded display",float(H(upper)/H(lower)),float(A(upper)/A(lower)))
