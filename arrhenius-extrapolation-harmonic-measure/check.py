import math
from fractions import Fraction as F
r,u=F(1,4),F(2,3)
for m in (1,3,6,12):
    A=u**m; B=(r*r/u)**m
    assert B/A==(r/u)**(2*m)<1
    # S_m' / (m Φ' Φ^(m−1)) at a positive real annulus coordinate.
    assert (A-B)/A==1-(r/u)**(2*m)
    print(m, float((A-B)/A))
a,z=.3,.7
v=math.acosh(z/a)
low=1-v/math.acosh(1/a)
hi=1-v/math.asinh(1/a)
assert 0<low<hi<1
print("illustrative harmonic measure bracket",round(low,6),round(hi,6))
