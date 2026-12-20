from cmath import cosh,phase,sinh,sqrt
from fractions import Fraction as Q
from math import pi
def root(b):
    lo,hi=0,pi*pi/2
    for _ in range(60):
        q=(lo+hi)/2; z=sqrt(1j*q)
        if phase(cosh(z)+b*sinh(z)/z) < pi/4: lo=q
        else: hi=q
    return (lo+hi)/2
roots=[root(b) for b in [0,1,10,1000]]
assert all(x<y for x,y in zip(roots,roots[1:]))
assert roots[-1]<pi*pi/2 and abs(phase(cosh(sqrt(1j*pi*pi/2)))-pi/2)<1e-13
a,c,y,T=Q(4,10),Q(7,10),Q(2,10),Q(1)
assert T-max(a,c)-(min(a,c)-y)==T+y-a-c
print("positive Robin cutoffs strictly increase toward Dirichlet")
print("exact insulation crossing: pi^2/2")
print("compressed Green kernel difference: separable")
