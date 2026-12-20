from fractions import Fraction as Q
# sin(theta/2)*cos(theta), d_theta[sin(theta/2)*sin(theta)]
c1,c3=-Q(1,2),Q(1,2)
d1,d3=-Q(1,4),Q(3,4)
assert c1/2+d1==-Q(1,2) and c3/2+d3==1
from math import pi, sin, cos
for t in [j*pi/41 for j in range(-41,42)]:
    assert abs(sin(t/2)*cos(t) -float(c1)*sin(t/2)-float(c3)*sin(3*t/2))<1e-14
    assert abs(.5*cos(t/2)*sin(t)+sin(t/2)*cos(t)-float(d1)*sin(t/2)-float(d3)*sin(3*t/2))<1e-14
for eta in (Q(1,4),Q(1),Q(7,3)):
    theta=1/(eta+Q(1,2))
    assert theta*eta==1-theta/2
print('two exact antiplane moment coefficients and sharp displacement-noise balance: PASS')
