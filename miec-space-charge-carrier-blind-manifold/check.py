from fractions import Fraction as F
for t in (F(1,5),F(3,7)):
    S,C=F(11),F(13)
    for B in (S,C,F(2),F(5)):
        bp,be=t*B,(1-t)*B
        assert bp+be==B
        assert -(1-t)*bp+t*be==0
        assert (1-t)**2*bp+t*t*be==t*(1-t)*B
    assert (t*S)/S==t
print("exact transport, storage and contact cross-term cancellations for two distinct non-swapped fractions")
