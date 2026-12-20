from fractions import Fraction as F
def mul(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):
   c[i+j]+=u*v
 return c
def deriv(a):
 return [i*a[i] for i in range(1,len(a))]
def integ(a,r):
 return sum(v*r**(i+1)/F(i+1) for i,v in enumerate(a))
v=[F(1),F(-1),F(1,4)]
w=[F(0),F(-2,3),F(1,2),F(-1,12)]
wprime=deriv(w)
assert deriv(wprime)==[-c for c in deriv(v)]
assert sum(c*2**i for i,c in enumerate(w))==0
density=[2*c for c in v]
assert 2*integ(density,2)==F(8,3)
assert integ([0,0]+density,2)==F(8,15)
assert 2*integ(mul(wprime,wprime),2)==F(16,45)
print("Homogeneous, curvature, and slope constants: 8/3, 8/15, 16/45 (exact)")
print("Linearized compact-support profile: PASS")
