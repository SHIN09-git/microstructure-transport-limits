"""Exact dipole signs for eight-site local chains and phase-sector thresholds."""
from fractions import Fraction as F
from functools import lru_cache
n=8
@lru_cache(None)
def end(mask,j):
    if mask==(1<<j):return F(1)
    return sum(end(mask^(1<<j),i)/abs(i-j)**3 for i in range(n)
               if i!=j and mask&(1<<i))
p=sum(end((1<<n)-1,j) for j in range(n))
assert p>2
B=(F(-2),F(1),F(1))
D=tuple(x**7 for x in B)
assert D==(-128,1,1)
# An axial gradient twice as large as needed after the off-axis shift,
# and a transverse gradient whose longitudinal part is small, both strict.
long=(F(1),F(1),F(1))
trans=(F(1,32),F(1),F(0))
def form(v):return sum(a*b*b for a,b in zip(D,v))
assert form(long)<0<form(trans)
print("exact seven-link Newton dipole inertia (-128,1,1)")
print("ordered nonzero axial-distance weight:",p)
print("transverse and axial incident gradients give opposite eighth-encounter signs")
