from fractions import Fraction as F
import math
for lo,hi in ((0.8,0.9),(3.4,3.5)):
    assert lo*math.tan(lo)<1<hi*math.tan(hi)
coeff=(F(1,5),F(1,7))
sgn=(coeff[0],-coeff[1])
spec=lambda x,s: sum(a*a/(r+s) for a,r in zip(x,(F(3,4),F(12))))
assert all(spec(coeff,s)==spec(sgn,s) for s in (0,1,F(7,5)))
assert sgn!=coeff and sgn!=tuple(-x for x in coeff)
m=F(2,5)
assert m*(1-m)==F(6,25)
print("two even Robin modes bracketed; one sign flip preserves all squared residues")
print("midpoint reflection flips both signs; fixed mean excludes rail exchange")
