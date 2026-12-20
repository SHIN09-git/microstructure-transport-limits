from fractions import Fraction as Q
n=0
for t in (Q(0),Q(1,13),Q(1,3),Q(1,2),Q(1)):
 c=(1-t*t)/(1+t*t); s=2*t/(1+t*t)
 assert c*c+s*s==1
 for x in map(Q,range(-5,6)):
  for y in map(Q,range(-5,6)):
   v=(y+c*x)**2+(s*x)**2
   assert v==y*y+2*c*x*y+x*x
   assert v>=(1-c)*(x*x+y*y)
   assert v<=(1+c)*(x*x+y*y)
   n+=1
print("Exact rotation and ellipticity identities:",n)
for i in range(1,12):
 for j in range(i+1,13):
  ci=Q(i,13); cj=Q(j,13)
  F=lambda x:3-x*x
  assert (F(cj)-F(ci))/(cj-ci) <= (F(ci)-F(0))/ci
  assert F(ci) >= (1-ci)*F(0)+ci*F(1)
print("Concavity implications on a rational test parabola: PASS")
