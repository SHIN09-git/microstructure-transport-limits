from fractions import Fraction as Q
from math import cos,sin,pi
z=Q(1,70)
assert (1-35*z,1+35*z)==(Q(1,2),Q(3,2))
def force(th):
    a=1+float(z)*cos(6*th)
    b=-6*float(z)*sin(6*th)
    return complex(a,b)*complex(cos(th),sin(th))
for j in range(220):
    th=j/37
    assert abs(sum(force(th+2*pi*k/3) for k in range(3)))<1e-13
# Exact allowed Fourier integers: pi-evenness and 2pi/3 invariance.
assert [k for k in range(1,31) if k%2==0 and k%3==0]==[6,12,18,24,30]
print('hidden stiffness range and rotate-and-sum force identity: PASS')
