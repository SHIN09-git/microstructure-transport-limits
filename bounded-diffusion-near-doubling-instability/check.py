from fractions import Fraction as F
from cmath import tanh
from math import sqrt
def f(w):return 2-3/w
for w in [F(3,2),F(7,4),F(19,10),F(199,100),F(2)]:
 assert (1-f(w))/(3-w)==1/w
 assert f(w)+(1-f(w))*(3-w)/3==w/3
 assert 1<=3-w<=w and 0<=f(w)<=1
def d(w,z):
 P=tanh(z); S=lambda t:1/tanh(t)-1/t
 return z*(f(w)*P+(1-f(w))*S((3-w)*z)-S(w*z))
print('three summaries matched exactly through approaching doubling')
for delta in [.01,.005]:
 z=complex(1,1)*sqrt(.2/2)
 assert .002<abs(d(2-delta,z))/delta<.003
 print('window gap',delta,'sample spectral discrepancy divided by gap',round(abs(d(2-delta,z))/delta,6))
assert F(-3,4)/3+F(3,4)/45+F(1,2)*3/45+F(12,45)==F(1,15)
print('PASS')
