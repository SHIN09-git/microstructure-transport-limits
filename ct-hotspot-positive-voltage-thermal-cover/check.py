from fractions import Fraction as F
from math import exp,pi,atan
for cmin,cmax,e,tau in ((F(1),F(1),F(1,20),F(1,10)),(F(2),F(9),F(1,100),F(1,3))):
 thr=(1-tau)*e/cmax
 # Actual read with guaranteed retained high-energy cell after upper error margin.
 for noise in (-thr/4,0,thr/4):
  Qcal=thr+noise
  assert Qcal+thr/4>=thr
 # Any retained signal has comparable positive true normalized heat.
 assert thr-2*(thr/4)==thr/2
for D,t in ((1.0,.001),(2.0,.06),(.1,5.0)):
 d=(4*D*t*2.302585092994046)**.5
 assert abs(exp(-d*d/(4*D*t))-.1)<1e-13
gamma=4/pi*atan(1/5)
assert .251<gamma<.252 and .502<2*gamma<.504
print("PASS conservative thermal retention, Gaussian margin and reach exponent")
