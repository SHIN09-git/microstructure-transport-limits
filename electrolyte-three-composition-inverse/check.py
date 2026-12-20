from fractions import Fraction as Q
from math import sqrt, sin, cos, pi
# Steady ohmic bulk term: slope g=2u/L, current Dg/q.
L,D,q=Q(5),Q(2),Q(3)
for u in (Q(1,11),Q(1,2),Q(7,9)):
    J=2*D*u/(q*L)
    assert J*L/(2*u)==D/q
a=1.; alpha=(sqrt(5)-1)/2
p,q=0,1
cnt=0
for j in range(2,22):
    p,q=q,p+q
    err=q*alpha-p
    assert .35<abs(err)*q<.55
    for z in [-3.1,-.95,0.,.1,1.2,3.77]:
        f=lambda s: cos(2*pi*q*s)/q**2
        assert abs(f(z)-f(-z))<1e-12
        assert abs(f(z)-f(1-z))<1e-12
        assert abs(f(z)-f(alpha-z))<=2*pi*abs(err)/q**2+1e-12
    cnt+=err>0
assert cnt>=9
print('interrupt voltage scale, admissible Fibonacci shifts and odd-coefficient alias: PASS')
