from fractions import Fraction as Q
from cmath import phase, sqrt, sinh
from math import pi
q_star=pi*pi/2
def phi(q):
    k=sqrt(1j*q)
    return phase(sinh(k)/k)
assert abs(phi(q_star)-pi/4)<1e-13
assert phi(0.99*q_star)<pi/4<phi(1.01*q_star)
# Test exact primitive loss in a binary adjacent exchange at the clamp:
# integral from 0 to e of ((l+x)^4-(l-x)^4)/4.
l=e=Q(1,10)
primitive=l**3*e**2+l*e**4/2
assert primitive==Q(3,2)*e**5
print("constant-coefficient cutoff: pi^2/2")
print("terminal critical adjacent exchange scale: fifth power")
