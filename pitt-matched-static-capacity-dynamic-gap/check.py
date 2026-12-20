#!/usr/bin/env python3
from fractions import Fraction as F
d0=F(5,6)
A=[F(1)]*3;B=[d0,d0,2*d0]
assert sum(1/x for x in A)==sum(1/x for x in B)==3
assert sum((1/x)*x for x in B)/3==1
chi_times=[6*x for x in B]
assert all(x.denominator==1 for x in chi_times)
val=sum(F(1,2)**int(z)/x for x,z in zip(B,chi_times))-F(3,64)
assert val==F(147,5120)
assert val/9==F(49,15360)
for eps in (F(1,20),F(1,200),F(1,2000)):
    assert F(5,2)/(d0-eps)>3>F(5,2)/(d0+eps)
print('exact static arrangement matching coefficient = 3; finite-screened bracket = 147/5120')
print('strict limiting geometric resistance gap = 49/(15360 pi)')
print('separation tuning changes static sign on each side of 5/6: PASS')
