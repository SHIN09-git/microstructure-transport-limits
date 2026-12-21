"""Exact coefficients of the eight-site charge/axial-polarization word."""
from fractions import Fraction as F
from functools import lru_cache
n=8
def kernel(i,j,u,v):
    d=i-j;r=abs(d)
    return ((F(1,r),F(d,r**3)),(F(-d,r**3),F(-2,r**3)))[u][v]
@lru_cache(None)
def word(mask,i,u):
    a=[F(0)]*(n+1)
    if mask==1<<i:
        if u==0:a[1]=F(1)
        return a
    for j in range(n):
        if i==j or not mask&(1<<j):continue
        for v in (0,1):
            x=kernel(i,j,u,v)*(-1 if u else 1)
            p=word(mask^(1<<i),j,v)
            k=(u==0)
            for q in range(n+1-k):a[q+k]+=x*p[q]
    return a
P=[sum(word((1<<n)-1,i,0)[q] for i in range(n)) for q in range(n+1)]
assert P[:2]==[0,0] and all(z>0 for z in P[2:])
assert P[2]==F(5296664705442049276921,139994313984000000000)
assert P[8]==F(3033594247,13608000)
print("exact local charge-terminal polynomial: all seven coefficients of w^2,...,w^8 are strictly positive")
print("w^2 and w^8 coefficients:",P[2],P[8])
print("orders: transverse epsilon^24/delta^21; charge endpoints add delta^-2 times a positive polynomial comparable to w^2")
