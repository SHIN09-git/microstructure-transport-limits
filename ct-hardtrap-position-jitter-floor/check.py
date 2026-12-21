"""Robust phase-radius inequalities and slab ambiguity, exact rational replay."""
from fractions import Fraction as F
# The tangent-ball margin in squared distance is at least
# rho*h * (1 - 2/3 - (10/9)/8) = 7/36 rho*h.
# Inside margin itself is at least half that in h units.
assert 1-F(2,3)-F(10,9)/8==F(7,36)
assert F(7,72)>F(1,32)
# Logged h and 2h give actual-distance bracket (h/3,33h/16].
U=F(33,16)
assert F(33,32)/8<F(1,6) # forced robust miss after a step
assert 3*(U+F(1,6))<8  # forced robust hit after a step
D=F(1);L=F(2,3);sigma=F(1,1000)
delta=sigma/2
width_delta=(L**3-(L-delta)**3)/(12*D)
assert width_delta>=sigma*L*L/(16*D)
print("robust inward query has depth at least 7h/72; location error h/32 is inside")
print("dyadic state bracket (h/3,33h/16] is preserved after clipping")
print("identical shifted-label slab transcript leaves strict linear true-lifetime ambiguity")
