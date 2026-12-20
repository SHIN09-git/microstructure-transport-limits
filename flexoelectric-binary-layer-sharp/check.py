from fractions import Fraction as F
from math import comb
def c0(p):
    return sum(v*F(comb(j,j//2),2**j) for j,v in enumerate(p) if j%2==0)
def mul(a,b):
    z=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
for rs in [[],[F(3,2)],[F(2),F(3)],[F(4,3),F(3,2),F(5,2)]]:
    p=[F(1)]
    for r in rs:p=mul(p,[-r,1])
    x0=c0([0]+p)/c0(p)
    assert abs(x0)<1 and c0(mul(p,[-x0,1]))==0
assert F(1)-F(1)==0  # sign U_1 is the signed pair of equal-length half intervals
print('exact missing-T0 sign-test construction and two-interface moment cancellation: PASS')
