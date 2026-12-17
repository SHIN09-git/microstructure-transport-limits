#!/usr/bin/env python3
from fractions import Fraction as F
from math import floor
from itertools import product

def circular_overlap(x):
    # h normalized by ξ and uniform in [0,3]; W is the length-one window ending at x.
    j0=floor(x)-3
    return sum(max(F(0), min(x,F(j)+F(1,4))-max(x-1,F(j)))
               for j in range(j0,j0+7))
# The piecewise-affine overlap can change slope only if either counted
# endpoint meets a j or j+1/4. Check all such breakpoints in a period.
breaks=sorted({F(0), F(3)} | {F(j)+r for j,r in product(range(3),(F(0),F(1,4)))})
assert all(circular_overlap(x)==F(1,4) for x in breaks)
assert F(1,4)+F(1,3)-F(1,12)==F(1,2)
print('complete interval breakpoints:',*[str(x) for x in breaks])
print('intersection', F(1,12), 'each coordinate sectional area', F(1,2))
for m,c in [(1,500),(2,500),(4,500),(8,500),(8,2000)]:
    AL=F(1,4); BU=3*(1+F(8,m*m))/c
    print(f'm={m} c={c} A_low={AL} B_high={BU} ratio_low={AL/BU} ({float(AL/BU):.10f})')
    if (m,c)==(8,500): assert AL/BU==F(1000,27)>F('37.03')
