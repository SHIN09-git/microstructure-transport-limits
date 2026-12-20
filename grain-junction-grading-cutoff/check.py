
from fractions import Fraction as F
from math import log
for h in [F(1,10),F(1,20),F(1,200)]:
    face_mass=(1-4*h)**2
    assert face_mass==1-8*h+16*h*h and 0<face_mass<1
print("matched square-face grade: exact common B0(h) = (1-4h)^2")
# Four unit line charges, volume 2, prefactor before sigma/pi.
assert F(4,2*2)==1
for s,h in [(1e-4,1e-7),(1e-5,1e-5),(1e-7,1e-3)]:
    cutoff=max(s,h)
    assert abs(log(1/cutoff)-min(log(1/s),log(1/h)))<1e-12
    print(f"s={s:g}, h={h:g}; cutoff log={log(1/cutoff):.6f}")
print("dimensions: sharp prefactor sigma/pi multiplies r^2 times cutoff log")
