from fractions import Fraction as Q
from math import comb, pi, cos, exp, sin, asin, factorial
from cmath import exp as cexp

def mean_monomial_product(j, n):
    # cos(theta)^j = 2^-j sum_a binom(j,a) exp(i(j-2a)theta).
    if j < n or (j-n)%2:
        return 0
    return Q(comb(j,(j-n)//2),2**j)
for n in (8,16,32):
    for j in range(n-4):
        assert sum(c*mean_monomial_product(j+v,n)
                   for c,v in ((1,0),(-2,2),(1,4))) == 0
x,h,c=Q(3,7),Q(2,5),Q(4,7)
for j in range(8):
    assert sum((-1)**a*comb(j,a)*x**a for a in range(j+1))/c**j == ((1-x)/c)**j
print('polynomial moments and normalized finite differences: PASS')
for n in (8,32,128):
    for j in range(501):
        t=j*pi/500
        z=(1+cos(t))/2
        A=1+z/7
        psi=sin(t)**3*cos(n*t)
        B=asin(psi/(n*A))
        assert abs(A*(cexp(1j*B)-cexp(-1j*B))-2j*psi/n)<1e-15
assert Q(4**36,factorial(36)) < Q(1,10**18)
print('nonlinear phase cancellation and factorial remainder sample: PASS')
