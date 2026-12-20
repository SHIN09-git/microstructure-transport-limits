
from collections import Counter
from fractions import Fraction as F
def charges(shift):
    out=Counter()
    for x, y in [(F(0),0),(shift,1)]:
        out[(x,(y+1)%2)] += 1
        out[(x,y)] -= 1
    return {k:v for k,v in out.items() if v}
assert not charges(F(0))
v=charges(F(1,2))
assert len(v)==4 and sum(v.values())==0
assert sum(w*w for w in v.values())==4
assert F(sum(w*w for w in v.values()),2*2)==1 # coeff times pi
# Biot-free radial-energy factor: angular measure 2*pi times (c/(2*pi))^2.
for c in [F(1),F(-1,3),F(5,4)]:
    annulus_over_log_times_pi=2*(c/2)**2
    linear_pairing_over_log_times_pi=c*(c/2)
    assert annulus_over_log_times_pi==linear_pairing_over_log_times_pi
print("aligned excision: all common edge charges cancel")
print("half-shift: four unit lines, two +1 and two -1; coefficient times pi = 1")
print("radial trial: bulk annulus coefficient equals linear pairing, exact")
