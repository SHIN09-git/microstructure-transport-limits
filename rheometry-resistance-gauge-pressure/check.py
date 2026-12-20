#!/usr/bin/env python3
from fractions import Fraction as F
from math import factorial,log
import cmath as c
def mat(s,m,l):
    v=c.sqrt(s*m)
    z=c.cosh(v*l)
    w=c.sinh(v*l)
    return ((z,w/v),(v*w,z))
def mul(a,b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def forced(s, masses, resistances, a):
    # W, W' are homogeneous after subtracting local constant particular a/(s*m).
    C,D=0,0
    T=((1,0),(0,1))
    for m,l,aj in zip(masses,resistances,a):
        P=mat(s,float(m),float(l)); K=float(aj/m)/s
        C,D=P[0][0]*C+P[0][1]*D+(1-P[0][0])*K,P[1][0]*C+P[1][1]*D-P[1][0]*K
        T=mul(P,T)
    return C/T[0][1],T
a=(F(1),F(1)); aa=(F(1,2),F(3,2)); ell=(F(1,2),F(1,2)); m=(F(1),F(2))
phys=lambda z:sum(x*y for x,y in zip(z,ell))
assert phys(a)==phys(aa)==1 and phys(m)==F(3,2)
assert list(x/y for x,y in zip(m,a))!=list(x/y for x,y in zip(m,aa))
for w in (.1,1,4):
    y,T=forced(1j*w,m,ell,a)
    yy,TT=forced(1j*w,m,ell,aa)
    assert T==TT and abs(y-yy)>.1
    const,S=forced(1j*w,m,ell,m)
    rhs=(S[0][0]-1)/S[0][1]/(-1j*w)
    assert abs(const-rhs)<1e-13
print('identical shear, distinct pressure, density-proportional control: PASS')
for n in (8,16,32):
    k=n+1
    d=F(2)**k/factorial(2*k-1)
    ratio=F(2,(2*k)*(2*k+1))
    tail=d/(1-ratio)
    assert 0<d<tail<2*d
    print('n=%d: log tail bound %.3f'%(n,log(tail.numerator)-log(tail.denominator)))
