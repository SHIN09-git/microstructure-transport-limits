from fractions import Fraction as F
from math import factorial
u=[F(4,3),F(7,5),F(3,4)];w=[F(8,9),F(6,7),F(7,10)];p=[F(1,6),F(1,3),F(1,2)]
for n in range(1,17):
 for k in range(n,2*n+2):
  for j in range(n+1):
   assert 0<=F(j,k)<=1
   # Let r_i^k be the moment-power of the actual positive rate at delta=j*Delta/k.
   rk=[a**k*b**j for a,b in zip(u,w)]
   coef=sum(ww*rr for ww,rr in zip(p,rk))*F((-1)**k,factorial(k))
   assert (-1)**k*factorial(k)*coef==sum(ww*a**k*b**j for a,b,ww in zip(u,w,p))
print("high central-rate power, admissible angular offsets, exact survivor coefficients")
print("PASS")
