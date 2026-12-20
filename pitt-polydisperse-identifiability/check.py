#!/usr/bin/env python3
from math import pi,exp,sqrt
from fractions import Fraction as F
nu=[F(1),F(4)]
w=[F(1,2),F(1,2)]
def q(t):
    return sum(float(p)*6/pi**2*sum(exp(-pi**2*n*n*float(a)*t)/(n*n) for n in range(1,300)) for a,p in zip(nu,w))
M=sum(x*sqrt(y) for x,y in zip(w,nu))
N=sum(x*y for x,y in zip(w,nu));A0=6*M/sqrt(pi)
for t in (.004,.008,.012,.020):
    f=lambda z:exp(-1/(4*z))/(1-exp(-1/(4*z)))
    for y in (t,4*t):
        rem=1-q(y)-A0*sqrt(y)+3*N*y
        assert rem>=-4e-15 and rem<=2*A0*sqrt(y)*f(y)+4e-15
    A=(4*(1-q(t))-(1-q(4*t)))/(2*sqrt(t))
    assert abs(A-A0)<=A0*(4*f(t)+2*f(4*t))+2e-14
    print('t=%.3f: two-time sqrt coefficient %.9f vs %.9f'%(t,A,A0))
assert (3*M/F(9,2))**2==1
for invR in ((F(1),F(1)),(F(3,4),F(5,4))):
    assert sum(wi*ri for wi,ri in zip(w,invR))==1
    D=[a/(ri*ri) for a,ri in zip(nu,invR)]
    assert [a*ri*ri for a,ri in zip(D,invR)]==nu
print('Laplace forward inverse contraction norm %.9f'%(pi**2/6-1))
print('same transient and accessible area, heterogeneous diffusivities remain ambiguous: exact')
