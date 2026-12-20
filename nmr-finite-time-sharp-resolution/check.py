from fractions import Fraction as F
# Squared cap proxy gives rational arithmetic for d=2 exponent α=3/2.
def cap2(t,w):
 z=F(1)
 for u in w:
    if u:z*=min(F(1),t/u)**3
 return z
for w in [(F(1),F(1),0),(F(1),F(1,4),F(3,4)),(F(1,8),F(1),F(7,8))]:
 for t in [F(1,512),F(1,16),F(3,4)]:
    assert cap2(t/3,w)*3**9>=cap2(t,w)
    for c in [2,3,8]:
        assert cap2(c*t,w)<=c**9*cap2(t,w)
print('exact heterogeneous cap-weight and uniform doubling bounds: PASS')
