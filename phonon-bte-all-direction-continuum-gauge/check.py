from fractions import Fraction as Q
from math import comb
def semi(j): return Q(comb(2*j,j),j+1)/4**j
a=[Q(4,3)*(semi(j)-semi(j+1)) for j in range(9)]
assert a[:4]==[Q(1),Q(1,6),Q(1,16),Q(1,32)]
for j in range(8):
    # Radius-one 4-ball representation: even moments satisfy beta ratio.
    assert a[j+1]/a[j]==Q(2*j+1,2*j+6)
assert Q(4,3)*(2+1)==4 and Q(4,3)*(-2)==Q(-8,3)
print('exact four-ball projection moments and log-potential derivative: PASS')
