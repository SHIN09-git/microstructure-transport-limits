from fractions import Fraction as F
from math import comb,factorial
mu=[(F(1),F(2),F(2,3)),(F(3,2),F(3),F(1,3))]
for k in range(1,16):
 for b in (F(0),F(4,5),F(13,11)):
  p=sum(w*(x-b*e)**k for e,x,w in mu)
  q=sum(comb(k,j)*(-b)**j*sum(w*e**j*x**(k-j) for e,x,w in mu) for j in range(k+1))
  assert p==q
for n in range(1,64):
 w=[F((-1)**j*comb(n,j),2**(n-1)) for j in range(n+1)]
 assert sum(max(0,v) for v in w)==sum(max(0,-v) for v in w)==1
 assert all(sum(v*j**r for j,v in enumerate(w))==0 for r in range(n))
 assert abs(sum(v*j**n for j,v in enumerate(w)))==F(factorial(n),2**(n-1))
print("exact angular mixed coefficients; alternating forward-difference normalization")
print("PASS")
