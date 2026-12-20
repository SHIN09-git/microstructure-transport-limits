from fractions import Fraction as F
from math import exp
def law(l,r,m):
 if l==r:return [(m,F(1))]
 p=(m-l)/(r-l)
 assert 0<=p<=1
 return [(l,1-p),(r,p)]
cnt=0
for m in (F(2,7),F(1,2),F(4,5)):
 for z in (F(1,10),F(1,2),F(9,10)):
  v=z*m*(1-m)
  L=law(F(0),m+v/m,m);U=law(m-v/(1-m),F(1),m)
  for Q in (L,U):
   assert sum(a*p for a,p in Q)==m and sum((a-m)**2*p for a,p in Q)==v
  ex=lambda Q,t:sum(float(p)*exp(float(a)*t) for a,p in Q)
  for t in (1.,2.,4.):
   assert ex(U,t)>ex(L,t) and ex(L,-t)>ex(U,-t)
  cnt+=1
print(cnt,"exact moment matches and illustrative opposite MGF extremizers")
print("PASS")
