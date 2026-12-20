from fractions import Fraction as F
from math import factorial
# After n applications of (y² exp(E2*y) d/dy) to exp(delta*y), obtain
# exp((delta+n*E2)*y) times a polynomial with rational nonnegative coefficients.
def step(p,a):
 r=[F(0)]*(len(p)+2)
 for k,v in enumerate(p):
  r[k+2]+=a*v
  if k:r[k+1]+=k*v
 return r
for d,e in [(F(1),F(3)),(F(1,100),F(5,2)),(F(5),F(5))]:
 p=[F(1)]
 for n in range(1,15):
  p=step(p,d+(n-1)*e)
  assert all(v>=0 for v in p) and any(v>0 for v in p)
  if n==1:assert p==[0,0,d]
  if n==2:assert p==[0,0,0,2*d,d*(d+e)]
print("three positive Arrhenius barrier gaps, fourteen exact complete-monotonicity recurrence orders")
print("PASS")
