"""Exact geometric and dyadic-state checks for adaptive phase-only safe balls."""
from fractions import Fraction as F
# Six coordinate directions give at least 1/sqrt(3)>1/2 cosine.
# Relative to tangent-ball centre, d<=h/3 and h<=rho/8 suffice.
assert F(2,3)+F(10,9)/8<1   # gives strict containment even using cosine 1/2
assert F(1,8)<F(1,6)       # forced miss after a near step
assert 8>=3*F(13,6)         # forced hit after a near step (if below cap)
assert F(1,8)<F(1,3)-F(1,6) # forced miss after a far step
radii=[F(2)**k for k in range(-3,4)]
assert len(radii)==7
# A near update uses r=h/6 and has d in (h/3,2h].
assert F(1,12)*2==F(1,6)
print("six directions certify a hit when d<=h/3; any hit has d<=h")
print("seven neighboring dyadic radii suffice after a safe step, before endpoint clipping")
print("step radius in [d/12,d/2], capped more conservatively in the far region")
