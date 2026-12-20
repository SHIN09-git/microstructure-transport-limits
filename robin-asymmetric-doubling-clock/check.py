from fractions import Fraction as F
import math
for j in range(1,50):
 # Tripling endpoint signs with unequal faces, full spectral indices.
 assert F((3*j+1)**2,9)>j*j
 assert F((3*j+2)**2-1,9)<(j+1)**2-1
def z(j,x,y):
 a,b=j*math.pi,(j+1)*math.pi
 for _ in range(60):
  u=(a+b)/2
  if u<j*math.pi+math.atan(x/u)+math.atan(y/u):a=u
  else:b=u
 return (a+b)/2
def gap(j,x,y):
 return z(j,x,y)**2-z(0,x,y)**2
for x,y in ((.1,.1),(.3,.7),(3.,30.),(.01,20.),(99.,100.)):
 for j in range(1,11):
  assert gap(2*j,2*x,2*y)/4<gap(j,x,y)<gap(2*j+1,2*x,2*y)/4
assert gap(4,.003,.009)/9>gap(1,.001,.003)
assert gap(4,30000,90000)/9<gap(1,10000,30000)
print("exact full-spectrum endpoint comparisons and illustrative asymmetric doubling checks")
print("PASS")
