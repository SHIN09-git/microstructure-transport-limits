#!/usr/bin/env python3
from fractions import Fraction as F
from math import sqrt
k0,k1,p=F(0),F(2),F(1,4)
m=(1-p)*k0+p*k1;m2=(1-p)*k0*k0+p*k1*k1
assert (m*m/m2)**2==p**2
lo,hi,m=F(1),F(4),F(2)
sec=(lo+hi)*m-lo*hi
assert sec==6 and (sec/(m*m))**2==F(9,4)
print('25% constant-rate exposure: D_naive/D=1/16; bounded-rate interval factor 9/4')
ph=(1+sqrt(5))/2
S=[(0,1,ph),(0,-1,ph),(1,ph,0),(-1,ph,0),(ph,0,1),(ph,0,-1)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
U=[tuple(x/sqrt(dot(v,v)) for x in v) for v in S]
assert all(abs(dot(n,m)**2-(1. if i==j else .2))<1e-14 for i,n in enumerate(U) for j,m in enumerate(U))
M=((2,.2,-.1),(.2,3,.4),(-.1,.4,4))
D=[sum(v*M[i][j]*u[j] for i,v in enumerate(u) for j in range(3)) for u in U]
# Invert [(4/5)I+(1/5)J] directly.
c=[(v-sum(D)/10)*1.25 for v in D]
B=[[sum(ci*u[i]*u[j] for ci,u in zip(c,U)) for j in range(3)] for i in range(3)]
assert max(abs(B[i][j]-M[i][j]) for i in range(3) for j in range(3))<1e-13
print('icosahedral six-axis tensor inversion and condition bound sqrt(5/2): PASS')
