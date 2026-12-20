#!/usr/bin/env python3
from math import sqrt,cos,sin,pi
from fractions import Fraction as F
A=(1,4,9);t=.4
def read(theta):
    n=(cos(theta),sin(theta),0)
    w=(-.8*sin(theta),.8*cos(theta),.6)
    s=sum(z*a*a for z,a in zip(A,n));q=sum(z*a*a for z,a in zip(A,w));b=sum(z*a*c for z,a,c in zip(A,n,w))
    if b/sqrt(q)>=t:return sqrt(q)
    return t*b/s+sqrt((1-t*t/s)*(q-b*b/s))
for N in (32,64,128,256):
    hw=2*pi/N
    ep=max(abs(read(hw*(i+r/20))-((1-r/20)*read(hw*i)+(r/20)*read(hw*(i+1)))) for i in range(N) for r in range(1,20))
    assert ep<hw**2
    print('N=%d: max sampled interpolation error %.8g'%(N,ep))
for N in (8,32,128,512):
    ell=F(1,10*N); t=F(0);c0=F(1,4);a=F(1,256)
    assert 1+4*a*ell**2-(t+c0*ell)**2 < 1-t*t
print('positive-curvature perturbation margin (worst t=0): exact rational PASS')
