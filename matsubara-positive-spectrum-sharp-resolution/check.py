from fractions import Fraction as F
from math import prod
for N in (4,7,11):
    nodes=[F(2*i-1) for i in range(1,N+1)]
    def P(w):return prod((z-w)/(z+w) for z in nodes)
    assert all(P(w)==0 for w in nodes)
    assert all(prod(abs(z-w)/(z+w) for z in nodes if z!=w)>0 for w in nodes)
print('odd Matsubara sequence: exact first-N Blaschke zeros, no repeated-node denominator')
# Independence of even support weights and conjugate data: direct symmetric Cauchy response.
for w in (F(1),F(3),F(9)):
    response=(w/(w*w+1)+2*w/(w*w+4))/3
    compact=(F(1,3)/(1+1/(w*w))+F(2,3)/(1+4/(w*w)))/w
    assert response==compact
print('symmetric positive spectral example: Cauchy and squared-energy forms agree at all three test nodes')
