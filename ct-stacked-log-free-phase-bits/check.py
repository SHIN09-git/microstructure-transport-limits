from fractions import Fraction as F
from random import Random
from math import ceil,log2
r=Random(21)
for level in range(1,8):
    h=F(1,2**level)
    for power in (2,3,4,5):
        w=(2*h)**power*7
        target=F(r.randrange(-999,1000),1000)*w
        lo=-w;hi=w
        repeat=ceil(log2(7))+power
        for _ in range(repeat):
            mid=(lo+hi)/2
            if mid<=target:lo=mid
            else:hi=mid
        assert lo<=target<=hi and (hi-lo)/2<=h**power
        high_prob=(target+w)/(2*w)
        assert high_prob*w+(1-high_prob)*(-w)==target
print('constant-depth refinement and one-bit residual identities',28)
print('PASS')
