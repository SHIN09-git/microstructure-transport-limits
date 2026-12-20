from fractions import Fraction as F
from math import prod
m=F(2,5); W=lambda t:F(1,2)<=t<=F(3,4)
s=(1,4,9,16)
Q=lambda t:prod(t+x for x in s)
p=lambda t:t*(1-t)*(t-F(1,2))**2
q=lambda t:t*(1-t)
xs=(F(0),F(1,2),F(1))
for a in (F(0),F(1,5),F(3,5)):
    w=(a,m,1-m-a)
    assert sum(w)==1 and all(x>=0 for x in w)
    assert sum(p(t)*u/Q(t) for t,u in zip(xs,w))==0
    assert sum(q(t)*u/Q(t) for t,u in zip(xs,w))==m/(4*Q(F(1,2)))
    assert sum(u for t,u in zip(xs,w) if W(t))==m
print('three different positive laws with exact rational moment constraints each have closed-window mass 2/5')
print('tagging the middle atom as exterior leaves the data fixed but gives zero tagged-window mass')
