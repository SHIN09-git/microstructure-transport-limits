from fractions import Fraction as F
from math import pi, atan
for j in range(1,80):
 for m in (2,3,4,5,8,15):
  base=j*(j+1)
  left=F((m*j)*(m*j+1),m*m)-base
  right=F((m*j+1)*(m*j+2),m*m)-base
  assert left<0
  assert (right>0)==(m<=3)
  assert F((m*j+1)**2,m*m)>j*j
def z(x,j):
 lo,hi=j*pi,(j+.5)*pi
 for _ in range(60):
  p=(lo+hi)/2
  if p<j*pi+atan(x/p):lo=p
  else:hi=p
 return (lo+hi)/2
def gap(x,j):return z(x,j)**2-z(x,0)**2
for m in (2,3):
 for j in range(1,9):
  for x in (.01,.3,1.,5.,17.,99.):
   assert gap(m*x,m*j)/(m*m)<gap(x,j)<gap(m*x,m*j+1)/(m*m)
assert gap(.004,5)/16>gap(.001,1) and gap(40000,5)/16<gap(10000,1)
print("absorbing gaps, safe 2x/3x finite samples and an unsafe 4x resonance bracket")
print("PASS")
