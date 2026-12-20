#!/usr/bin/env python3
import cmath as c
from fractions import Fraction as F
from math import pi
def prod(a,b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def layer(s,rho,mu,d):
    z=c.sqrt(rho*s/mu); a=c.cosh(z*d)
    return ((a,c.sinh(z*d)/(mu*z)),(mu*z*c.sinh(z*d),a))
def slip(B): return ((1,B),(0,1))
def val(T): return T[1][1]/T[0][1]
rho=mu=F(1); B=F(1,10); d=F(1,100); ml=d/(B+d/mu)
def exact(H):
    R=H/mu+2*B
    A=8*rho*B/(mu*R*R)*(H*d/2-d*d/3)+8*rho*B*B*d/(3*R*R)
    assert A>0
    return R,A,-R*R*A/8
for H in [F(1),F(2)]:
    R,A,bp=exact(H)
    s=1e-3j
    M=layer(s,float(rho),float(ml),float(d))
    T=prod(prod(M,layer(s,1,1,float(H-2*d))),M)
    U=prod(prod(slip(float(B)),layer(s,1,1,float(H))),slip(float(B)))
    measured=-float(R)**2/2*(val(T)-val(U)).imag/s.imag
    assert abs(measured-float(bp))<1e-8
    O=prod(prod(slip(float(B)+float(bp)*s),layer(s,1,1,float(H))),slip(float(B)+float(bp)*s))
    assert abs((val(T)-val(O)).imag)<1e-9
    print(f'H={H}: R={R}; A={A}; inferred Bprime={bp}')
assert exact(F(2))[2]-exact(F(1))[2]==-F(1,2000)
for angle in (-0.99,-.6,-.2,0,.2,.6,.99):
    for mag in (1e-3,.1,1,10,100,1e4):
        s=mag*c.exp(1j*pi*angle)
        ll=c.sqrt(float(rho*ml)*s); lb=c.sqrt(s)
        t=c.tanh(float(d)*c.sqrt(float(rho/ml)*s)); r=lb/ll
        direct=ll*(r+t)/(1+r*t)
        f=((r*r-1)/r)*t/(r+t)/ll
        assert abs((1/(1/lb+f))/direct-1)<1e-12
        if angle>0: assert f.imag<=1e-12
        if abs(angle)<.5: assert f.real>=-1e-12
print('two-gap slope difference: -1/2000 exactly')
print('42 complex half-space transfers and Stieltjes-sign samples: PASS')
