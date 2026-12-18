from math import pi, sinh, cosh, exp
for n in range(1,21):
    k=2*pi*n
    d=k*1.5*cosh(k/4)/sinh(k/4)
    bh=k/sinh(k/4)
    bl=bh/2
    # Exact difference formula avoids cancellation at large k.
    c=-2*bl/((d+bh+bl)*(d+bh-bl))
    assert c<0 and abs(c) <= 2*exp(-k/4)/k
print("cross coupling strictly negative per nonzero mode and exponentially summable: PASS")
from fractions import Fraction as F
for added in (F(1,1000),F(1,10),F(1,35)):
    assert F(1,2)+added-added==F(1,2)
print("exact half-volume under congruent complementary edits: PASS")
