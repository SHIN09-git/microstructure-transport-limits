#!/usr/bin/env python3
from fractions import Fraction as F
from math import sqrt,tanh
def moments(counts):
    return [sum(n*r**p for n,r in counts) for p in range(4)]
x=moments([(57,2),(11,4)]);y=moments([(26,1),(42,3)])
assert x==[68,158,404,1160] and y==[68,152,404,1160]
assert -F(1,2)*8*(x[1]-y[1])/F(4,3)/x[3]==-F(9,580)
u=moments([(6,2),(1,4)]);v=moments([(4,1),(4,3)])
assert u==[7,16,40,112] and v==[8,16,40,112]
assert 4*(u[0]-v[0])/F(4,3)/u[3]==-F(3,112)
print('matched sphere populations: exact B2 change -9 k²/580; exact B3 change -3 k² sqrt(D)/112')
alpha=.7
def bessel_ratio(x):
    # Power series for I_1/I_0, using a shared scale-free sum for x<=100.
    t=1.;tot=1.;one=x/2
    for m in range(1,200):
        t*=x*x/(4*m*m)
        tot+=t
        one+=t*x/(2*(m+1))
    return one/tot
for tag,R,H,II2 in [('sphere',1.1,2/1.1,2/1.1**2),('cylinder',1.1,1/1.1,1/1.1**2)]:
    for z in (20,40,80):
        exact_dn=z/tanh(z*R)-1/R if tag=='sphere' else z*bessel_ratio(z*R)
        exact=alpha/(alpha+exact_dn)
        approx=alpha/z-alpha*(alpha-H/2)/z**2+alpha*(alpha*alpha-alpha*H+H*H/8+II2/4)/z**3
        assert abs(exact-approx)*z**4<2
    print(f'{tag}: exact radial Robin trace and three terms PASS')
