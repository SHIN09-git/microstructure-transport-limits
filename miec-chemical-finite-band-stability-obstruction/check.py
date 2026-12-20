from fractions import Fraction as F
from math import prod
u=[F(1,j*j) for j in (4,5,6,7)]
w=[1/prod(x-y for y in u if y!=x) for x in u]
N=len(u)
for n in range(N-1): assert sum(a*x**n for a,x in zip(w,u))==0
assert sum(a*x**(N-1) for a,x in zip(w,u))==1
s=F(1,5)
assert sum(a/(1+s*x) for a,x in zip(w,u))==(-s)**(N-1)/prod(1+s*x for x in u)
print("exact Vandermonde cancellation through order N-2")
print("bounded-band endpoint cross difference starts at order N-1")
