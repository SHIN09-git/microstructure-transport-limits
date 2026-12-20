from fractions import Fraction as Q
from math import pi, exp, sinh
assert Q(1,2)-Q(1,6)==Q(1,3)
assert pi**4*exp(-pi**2/2)/192<1/3
for p in (.01,.001,.0001):
    for x in (-1.,-.3,.8,1.):
        exact=p/sinh(p)*exp(p*x)-1
        approx=p*x+p*p*(x*x/2-1/6)
        assert abs(exact-approx)<p**3
for r in (2,3,4):
    eps=1e-8
    n=eps**(-(r-1)/(r+1))
    assert abs(n*eps/n**(-2/(r-1))-1)<1e-12
print('steady endpoint expansion, delay sign gap and minimax exponent: PASS')
