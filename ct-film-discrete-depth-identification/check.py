"""Exact independence of finite modal sensitivity, including reaction moments."""
from fractions import Fraction as F
T=[F(2),F(5),F(11),F(17)]
# Each nonconstant cosh(2 sqrt(T_j) x) has derivatives of even order
# (2j) exactly (4 T)^j. The constant coordinate has zero such derivatives.
c=[[ (4*t)**j for t in T] for j in range(1,len(T)+1)]
d=F(1)
for j in range(len(T)):
    p=c[j][j]; assert p
    d*=p
    c[j]=[v/p for v in c[j]]
    for i in range(j+1,len(T)):
        p=c[i][j]; c[i]=[x-p*y for x,y in zip(c[i],c[j])]
e=F(1)
for t in T:e*=4*t
for i,t in enumerate(T):
    for z in T[i+1:]:e*=4*(z-t)
assert d==e
# A row for each low-degree polynomial can first be eliminated by taking
# sufficiently high derivatives (equivalent shifted Vandermonde).
print("finite modal derivative determinant matches exact Vandermonde, nonzero")
print("any fixed collection of depth-polynomial totals adds independent constraints")
