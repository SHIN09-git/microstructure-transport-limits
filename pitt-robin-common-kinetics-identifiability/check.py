#!/usr/bin/env python3
from fractions import Fraction as F
from math import exp,expm1
a=F(3,2); lam=[F(1,2),F(2),F(3)]
weights=[F(1,4),F(1,2),F(1,4)]
mean=sum(x*w for x,w in zip(lam,weights))
B0=3*a*mean;B1=a*B0
M=max(abs(a-u) for u in lam);LM=max(lam)
def tail(z,l):
    q=2*z/l
    return 2*z/expm1(q) if q<700 else 0.
def W(z):
    return float(B0)-3*float(a*a)*sum(float(w*l)/(z+float(a-l)+tail(z,float(l))) for w,l in zip(weights,lam))
def remainder(z):return float(B1)*(float(M)+tail(z,float(LM)))/(z*(z-float(M)))
for z in (4,8,16,32,64):
    u,v=W(z),W(2*z)
    x=2*v-u; y=2*z*(v-u)
    assert abs(u-float(B0)+float(B1)/z)<=remainder(z)
    assert abs(x-float(B0))<=2*remainder(2*z)+remainder(z)
    assert abs(y-float(B1))<=2*z*(remainder(2*z)+remainder(z))
    print(f'z={z:2}: B0hat={x:.8f}, B1hat={y:.8f}; finite-s bounds PASS')
g=3*mean/F(2)
assert B0/g==3 and (B0*B0/(B1*g))**2==4
print('exact common kinetics K=3 and diffusivity D=4 from calibrated area')
