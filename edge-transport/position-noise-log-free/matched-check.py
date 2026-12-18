from fractions import Fraction as F
from math import pi, sinh, cosh
# Exact symbolic structure with any diagonal and positive pair of couplings.
D,bH,bL=F(19),F(4),F(2)
A=[[D,-bH,0,-bL],[-bH,D,-bL,0],[0,-bL,D,-bH],[-bL,0,-bH,D]]
for w,l in [([1,-1,1,-1],D+bH+bL),([1,-1,-1,1],D+bH-bL)]:
    assert [sum(a*x for a,x in zip(row,w)) for row in A]==[l*x for x in w]
assert 1/(D+bH+bL)-1/(D+bH-bL)<0
print("exact four-interface even/odd matrix and negative cross coupling: PASS")
k=2*pi
eta=0.5
D=k*(1+eta)*cosh(k/4)/sinh(k/4)
bH=k/sinh(k/4)
bL=eta*bH
c12=1/(D+bH+bL)-1/(D+bH-bL)
derivative=k*k*(1-eta)**2*c12
assert -0.18 < derivative < -0.08
print(f"signed x-conductivity phase derivative coefficient at pi/2: {derivative:.8f} times amplitude squared")
