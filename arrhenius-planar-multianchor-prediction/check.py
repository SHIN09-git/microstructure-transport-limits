from fractions import Fraction as F
for u in (F(0),F(1,11),F(3,7),F(1)):
 for c0 in (F(1,4),F(4,7)):
  z=1/(1-c0*u)
  for c in (F(1,5),F(1,2),F(4,5)):
   b=c/c0;a=1-b
   assert 1/(1-c*u)==z/(a*z+b)
   assert (-2*a*b/(a*z+b)**3>0)==(c>c0)
def mul(a,b):
 q=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):q[i+j]+=x*y
 return q
c=[F(1,9),F(1,6),F(1,4),F(1,2)]
def denom(C):
 q=[F(1)]
 for x in C:q=mul(q,[1,-x])
 return q
den=denom(c+[c[1]])
target=mul([1,c[1]],denom([x for j,x in enumerate(c) if j!=1]))
# (2 z1^2-z1)=(1+c1 u)/(1-c1 u)^2 with the same common denominator.
assert len(den)==6 and len(target)==5
for x in (F(0),F(3,8),F(1)):
 ev=lambda a:sum(v*x**j for j,v in enumerate(a))
 assert ev(target)/ev(den)==2/(1-c[1]*x)**2-1/(1-c[1]*x)
print("exact folded kernels, curvature reversal and shared rational degree")
print("PASS")
