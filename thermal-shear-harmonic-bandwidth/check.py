from math import sqrt, pi, atan, log
assert 1-4/pi*atan(.5) > .4
for n in (10,20,100,200):
    from math import factorial
    from fractions import Fraction as Q
    # ell=1, d=1/4, sqrt(2)<3/2, and n!>= (n/e)^n (elementary integral bound).
    assert (Q(3,8)**n)<Q(1,2**n)
    for r in (0.1,1,4,10,100,1000):
        H=1000
        u=max(0,log(H/r))
        v=1+max(0,u-log(1+u))
        assert (1+u)/2<=v<=1+u
for Omega in (.1,1,100,1e9):
    for w in (-Omega,0,Omega):
        z=complex(1,w)**.5
        assert z.real+1e-13 >= abs(z)/sqrt(2)
print('half-disk exponent, square-root sector and bandwidth inversion: PASS')
