from fractions import Fraction as Q
from math import ceil, log2
assert Q(1,8)*2+Q(7,8)/2 == Q(11,16) < 1
K=64
A=ceil(log2(32*K))
for k in (8,12,16,24):
    R=Q(1,2**k)
    J=16*2**k
    B=ceil(log2(32*(J+1)))
    assert Q(K,2**A)+Q(J,2**B)<=Q(1,16)
    assert J*A+K*B<=J*(A+1)
    print(k,'fixed-positive-bound',K,'screen barriers',A,B,'union bound',Q(K,2**A)+Q(J,2**B))
assert 1-3*Q(1,16)==Q(13,16)
