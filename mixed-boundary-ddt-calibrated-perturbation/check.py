from fractions import Fraction as F
from collections import defaultdict
def add(*sets):
 a=defaultdict(F)
 for c,m in sets:
  for k,v in m.items():a[k]+=c*v
 return {k:v for k,v in a.items() if v}
def D(m,r):return {r*k:v for k,v in m.items()}
four=lambda m: D(m,4)
def nu(T,B):return add((1,T),(1,four(B)),(-1,B))
n=0
for r in (F(5,4),F(3,2),F(2),F(7,3)):
 for m in range(2,8):
  mu={F(1):F(3,5),F(9,8):F(2,5)}
  S=add(*[(1,D(mu,r**j)) for j in range(1,m)])
  T1,B1,T2,B2=S,add((1,mu),(1,S)),four(S),mu
  assert nu(T1,B1)==nu(T2,B2)
  assert nu(T1,D(B1,r))==nu(T2,D(B2,r**m))
  assert sum(T1.values())==sum(T2.values()) and sum(B1.values())==m*sum(B2.values())
  n+=1
print("Positive calibrated-vs-uncalibrated alias identities:",n)
mu={F(1):F(3,5),F(9,8):F(-2,5)}
for r in (F(4,3),F(2),F(3,5)):
 for k in range(1,8):
  rhs=add(*[(1,D(add((1,D(mu,r)),(-1,mu)),r**j)) for j in range(k)])
  assert rhs==add((1,D(mu,r**k)),(-1,mu))
print("Compact-support telescope: PASS")
for gamma in (F(3,4),F(1,2),F(3,2),F(7,2)):
  classical=1/(1-gamma) if gamma<1 else F(1,gamma)/(1-F(1,gamma))
  assert classical==1/abs(gamma-1)
print("Calibrated amplitude inverse norm factor: PASS")
