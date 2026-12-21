"""Exact intervals for a deep, one-signed reaction change in a two-layer film."""
from fractions import Fraction as F
from math import isqrt
D=10**130
def r(x):
    x=F(x)*D
    return x.numerator//x.denominator,-(-x.numerator//x.denominator)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    L=[x*y for x in a for y in b]
    return min(L)//D,-(-max(L)//D)
def div(a,b):
    assert b[0]>0
    L=[F(x*D,y) for x in a for y in b]
    l,h=min(L),max(L)
    return l.numerator//l.denominator,-(-h.numerator//h.denominator)
def sq(x):
    return isqrt(x*D*D),isqrt(x*D*D)+1
def exp(t):
    a=b=r(1)
    for j in range(1,500):
        b=mul(b,div(t,r(j)))
        a=add(a,b)
    z=div(mul(b,t),r(500))
    assert t[1]<50*D
    return a[0],a[1]+2*z[1]
def tann(t):
    a=exp(mul(r(2),t))
    return div(sub(a,r(1)),add(a,r(1)))
def layer(q,L,bk):
    A=sq(q)
    t=tann(mul(r(L),A))
    return div(mul(A,add(bk,mul(A,t))),add(A,mul(bk,t)))
def response(l,mu):
    return layer(400+l,F(7,10),layer(mu+l,F(3,10),r(0)))
d=[]
for l in (0,9):
    w=sub(response(l,401),response(l,400))
    d.append((F(w[0],D),F(w[1],D)))
assert F("1.7e-14")<d[0][0]<d[0][1]<F("1.8e-14")
assert F("1.2e-14")<d[1][0]<d[1][1]<F("1.3e-14")
print("exact deep-layer increment at DC is in (1.7e-14,1.8e-14)")
print("the same increment at lambda=9 is in (1.2e-14,1.3e-14)")
