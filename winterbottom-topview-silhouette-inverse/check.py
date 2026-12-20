#!/usr/bin/env python3
from fractions import Fraction as F
from math import sqrt
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sm(a,x):return tuple(a*z for z in x)
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def uu(x):return sm(1/sqrt(dot(x,x)),x)
def cap_support(A,n,w,t):
    Aprod=lambda x:tuple(a*z for a,z in zip(A,x))
    s=dot(n,Aprod(n));q=dot(w,Aprod(w));b=dot(n,Aprod(w))
    if b/sqrt(q)>=t:return sqrt(q)
    return t*b/s+sqrt((1-t*t/s)*(q-b*b/s))
assert F(5,4)**2-F(3,4)**2==1
A=(1,4,9);t=.5
n=(.5,sqrt(.75),0.);v=(1.,0.,0.)
w=uu(sub(v,sm(dot(n,v),n)))
m=cap_support(A,n,w,t)
assert abs(m-sqrt(.75))<1e-13
for angle_scale in (.002,.001,.0005):
    beta=.5+angle_scale
    nn=(beta,sqrt(1-beta*beta),0.)
    ww=uu(sub(v,sm(dot(nn,v),nn)))
    alt=cap_support(A,nn,ww,t)
    assert 0<=alt-m<2*angle_scale**2
z=uu((1,2,3))
alpha=1/sqrt(sum(a*a/vv for a,vv in zip(z,A)))
p=sm(alpha,z);v=uu(tuple(a/vv for a,vv in zip(p,A)))
b=uu(sub(v,sm(dot(v,z),z)))
n=tuple(t/a*z0 + sqrt(1-t*t/a**2)*b0 for a,z0,b0 in zip((alpha,)*3,z,b))
assert abs(dot(n,p)-t)<1e-14 and dot(n,v)>0
w=uu(sub(v,sm(dot(n,v),n)))
s=cap_support(A,n,w,t)
assert abs(s-dot(w,p))<1e-14
assert dot(w,sm(alpha+.01,z))>s
assert F(1)**2+F(4,5)**2-F(1,2)**2==F(139,100)>1
print('exact sphere alias: (r,t)=(1,0) and (5/4,3/4)')
print('ellipsoid silhouette inradius %.8f; shifted views quadratic: PASS'%m)
print('truncation-aware ellipsoid projection rejects radial exterior: PASS')
print('larger-ball invariant square radius 139/100: exact')
