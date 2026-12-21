from fractions import Fraction as F

# The coarse scales sum H^2/r_j; the omitted fine scale is O(H).
cases=0
for k in range(4,49):
    for a in (1,3,5,7):
        H=F(a,2**(k+3))
        r=[F(1,2**j) for j in range(80) if F(1,2**j)>=16*H]
        assert r and 16*H<=r[-1]<32*H
        coarse=sum(H*H/x for x in r)
        assert coarse<=H/8
        assert coarse+r[-1]<=33*H
        cases+=1
print('exact dyadic endpoint summations',cases)

# Product second-difference identity (the algebra behind its closure).
from random import Random
rg=Random(731)
for j in range(100):
    a,b,c,d,e,f=[F(rg.randrange(-30,31),11) for _ in range(6)]
    assert a*d+c*f-2*b*e==b*(d+f-2*e)+e*(a+c-2*b)+(a-b)*(d-e)+(c-b)*(f-e)
print('exact second-difference product checks',100)
print('PASS')
