from fractions import Fraction as F
from math import prod

def gram_det(v):
    a=[[F(1,i+j+1) for j in v] for i in v]
    d=F(1)
    for k in range(len(v)):
        r=a[k][k]
        assert r>0
        d*=r
        for i in range(k+1,len(v)):
            w=a[i][k]/r
            for j in range(k+1,len(v)):
                a[i][j]-=w*a[k][j]
    return d

for s,k in (([0,2,4,6,8],1),([1,2,4,5,7,8],3),([0,1,3,4,6,7,9],8),([0,2,3,5,6,8,9,11],10)):
    q=gram_det(s+[k])/gram_det(s)
    rhs=F(1,2*k+1)*prod(F((k-i)**2,(k+i+1)**2) for i in s)
    assert q==rhs>0
    assert all(i in s or i+1 in s for i in range(max(s)))
    print('exact Cauchy Gram projection ratio and no consecutive omissions verified')
