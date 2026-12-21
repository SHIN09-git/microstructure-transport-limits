"""Exact signs and fixture bounds for a cylinder's curvature readout."""
from fractions import Fraction as F
from math import factorial
def eb(x,n=30):
    x=F(x)
    v=sum(x**j/factorial(j) for j in range(n+1))
    return v,v+x**(n+1)/factorial(n+1)/(1-x/(n+2))
l,h=eb(1)
s=(l-1/l)/2,(h-1/h)/2
J=(F(1,4)-1/(4*s[0]**2),F(1,4)-1/(4*s[1]**2))
assert F(68,1000)<J[0]<J[1]<F(70,1000)
# At P=R=lambda=D=L=1, a0=1, both curvature value and
# compensated u derivative are -2 J.  The sign is strict.
assert -2*J[1]<-F(13,100) and -2*J[0]<-F(13,100)
print("exact cylinder weighted normal-profile moment is in (0.068,0.070) at D=L=1")
print("azimuthal-minus-axial curvature coefficient and compensated derivative are both negative")
print("curved signature linear in epsilon*u competes with the flat cubic u^3")
