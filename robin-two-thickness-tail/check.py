from fractions import Fraction as F
import math
for m in range(2,12):
 assert F(m-1,3)>0 and 2*(1-F(1,m))>0
 assert m<m*m
# Inverse series w=x+a*x^2+b*x^3, x=w+w^2/3+2*w^3/15+...
a=-F(1,3);b=F(4,45)
assert a+F(1,3)==0 and b+2*a/3+F(2,15)==0
def z(x):
 a,b=0.,math.pi/2
 for _ in range(66):
  c=(a+b)/2
  if c*math.tan(c)<x:a=c
  else:b=c
 return (a+b)/2
for m in (1.2,2.,5.):
 rr=[m*m*(z(x)/z(m*x))**2 for x in (.001,.01,.1,1.,10.,100.,1000.)]
 assert m<rr[0] and rr[-1]<m*m and all(u<v for u,v in zip(rr,rr[1:]))
print("exact inverse-series coefficients and illustrative ratio monotonicity")
print("PASS")
