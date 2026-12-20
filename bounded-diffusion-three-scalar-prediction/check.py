from fractions import Fraction as F
from math import exp,pi,tanh,sqrt
R=[(F(2),F(3,5)),(F(4),F(2,5))]
L=[(F(1),F(1,10)),(F(3),F(9,10))]
for v in (R,L):
 B,A,C=[sum(w*r**j for r,w in v) for j in (-1,0,1)]
 assert (A,B,C)==(1,F(2,5),F(14,5))
 assert (C-A)/(A-B)==3 and (4*A-C)/(4*B-A)==2
for x in map(F,(3,4,5,100)):
 assert 3-12*x+4*x*x>0
for x in map(F,(4,5,8,100)):
 assert 2*x*x-9*x+6>0
def step(v,t):
 return sum(float(w)*sum(2/float(r)*exp(-pi*pi*m*m*t/float(r*r)) for m in range(1,150)) for r,w in v)
def Y(v,s):
 x=sqrt(s)
 return x*sum(float(w)*(1/tanh(float(r)*x)-1/(float(r)*x)) for r,w in v)
assert all(Y(R,s)<Y(L,s) for s in (.01,.1,1,3,10))
assert step(R,.25)<step(L,.25) and step(R,8)>step(L,8)
print('left/right physical measure matched the three rational controls')
print('positive real Laplace: right < left on synthetic check')
print('step at 0.25: right < left; step at 8: left < right')
print('PASS')
