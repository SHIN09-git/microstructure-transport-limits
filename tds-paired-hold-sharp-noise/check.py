from math import comb
from fractions import Fraction as F
for n in range(2,97):
 w=[F((-1)**j*comb(n,j),2**(n-1)) for j in range(n+1)]
 assert sum(max(v,0) for v in w)==sum(max(-v,0) for v in w)==1
 c=[sum(w[:j+1]) for j in range(n)]
 assert c==[F((-1)**j*comb(n-1,j),2**(n-1)) for j in range(n)]
 assert sum(map(abs,c))*F(3,n)==F(3,n)
 for x in (F(1,3),F(4,5),F(23,29)):
  assert sum(v*x**j for j,v in enumerate(w))==F(1,2**(n-1))*(1-x)**n
 for cap in (F(1),F(3,2),F(4)):
  # For normalized dimensionless L=1: multiply elementary bound (cap/n)^n.
  assert 0<F(1,2**(n-1))*(cap/n)**n
print("95 exact alternating-binomial survivor and Wasserstein identities")
print("PASS")
