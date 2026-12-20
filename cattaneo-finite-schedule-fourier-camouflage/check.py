from fractions import Fraction as F
from itertools import permutations
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
one=(F(1),F(0))
zero=(F(0),F(0))
def powc(z,n):
    r=one
    for _ in range(n): r=mul(r,z)
    return r
roots=[(F(2),F(1)),(F(3),F(1)),(F(4),F(2))]
for a in roots:
    u,v=powc(a,2)
    assert u>=0 and v>0 and add((u,v),(u,0))!=zero
z=[mul((-2,0),a) for a in roots]+[mul((-2,0),(a[0],-a[1])) for a in roots]
M=[[powc(a,i) for a in z] for i in range(len(z))]
D=zero
for p in permutations(range(len(z))):
    sign=(-1)**sum(p[i]>p[j] for i in range(len(z)) for j in range(i+1,len(z)))
    t=(sign,0)
    for i,j in enumerate(p): t=mul(t,M[i][j])
    D=add(D,t)
V=one
for i in range(len(z)):
    for j in range(i+1,len(z)): V=mul(V,add(z[j],neg(z[i])))
assert D==V and D!=zero
print("three modes; six-component real derivative rank = 6")
print("independent exact Vandermonde product/determinant:", *D)
print("all conductivity derivative prefactors nonzero")
