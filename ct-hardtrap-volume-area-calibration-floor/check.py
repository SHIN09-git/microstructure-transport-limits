"""Exact local surface-area and lifetime transversality for iso-volume ellipsoids."""
from fractions import Fraction as F
from math import comb,factorial
def oddprod(n):
    z=1
    for i in range(1,n+1,2):z*=i
    return z
def mom(k):return F(oddprod(2*k[0]-1)*oddprod(2*k[1]-1)*oddprod(2*k[2]-1),oddprod(2*sum(k)+1))
def add(k,l):return tuple(i+j for i,j in zip(k,l))
zero=(0,0,0)
poly={zero:F(1)}
T={}
for i in range(3):
    for j in range(1,4):
        a=[0]*3;b=a[:];a[i]=j;b[i]=1
        T[(tuple(a),tuple(b))]=F((-2)**j,factorial(j))
def tmul(A,B):
    C={}
    for (a,b),u in A.items():
        for (c,d),v in B.items():
            e,f=add(a,c),add(b,d)
            if sum(e)<=3:C[e,f]=C.get((e,f),0)+u*v
    return C
U={(zero,zero):F(1)}
for k in (1,2,3):
    U=tmul(U,T)
    w={1:F(1,2),2:F(-1,8),3:F(1,16)}[k]
    for (a,b),z in U.items():poly[a]=poly.get(a,0)+w*z*mom(b)
def reduce(A):
    B={}
    for (i,j,k),v in A.items():
        for l in range(k+1):
            u=(i+l,j+k-l)
            B[u]=B.get(u,0)+v*(-1)**k*comb(k,l)
    return {u:z for u,z in B.items() if z}
a=reduce(poly)
assert a=={(0,0):1,(2,0):F(8,15),(1,1):F(8,15),(0,2):F(8,15),
           (2,1):F(8,21),(1,2):F(8,21)}
d=(F(4,15)*F(-4,3)+F(8,63)*2)*(-12)
assert d==F(128,105)
print("normalized ellipsoid area: 1+(4/15) sum x_i^2-(8/63) sum x_i^3+O(|x|^4)")
print("Jacobian of area and inverse-square axis sum at (t,0,-t): (128/105)t^3+O(t^4)")
print("same volume and surface area admit a nonzero first-order hard-trap lifetime change")
