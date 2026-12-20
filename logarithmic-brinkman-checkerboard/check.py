from fractions import Fraction as F
from math import pi
for d in (F(-1),F(0),F(1,3),F(1,2),F(2,3),F(1),F(2)):
    S=2*d*d+2*(d-1)**2
    assert S==1+4*(d-F(1,2))**2
    print('E-square value difference',d,'sum of four squared corner jumps',S)
print('leading energy constant / pi', F(1,2))
print('leading mobility constant times pi', 2)
