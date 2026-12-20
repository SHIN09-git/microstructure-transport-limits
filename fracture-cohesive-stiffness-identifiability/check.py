from fractions import Fraction as Q
# Baseline Q(v)=3v + v(2-v) inside [0,2], chord endpoints (0,0),(2,6).
# Raise Q inside by a nonnegative polynomial with zero endpoint values.
for j in range(1,20):
    v=Q(j,10)
    q=3*v+v*(2-v)
    qp=q+Q(1,4)*(v*(2-v))**2
    assert 3*v<q<=qp
    for x in list(map(Q,range(-3,9))):
        assert x*v-qp<=x*v-q<=max(0,x*2-6)
from math import exp,sqrt
G,k,a=1.,1.,3.
assert G*a>sqrt(2*k*G)
v=sqrt(2*G/k)
assert k*v/2+G*(1-exp(-a*v))/v<sqrt(2*k*G)
print('exact hidden-opening envelope and smooth softening threshold comparison: PASS')
