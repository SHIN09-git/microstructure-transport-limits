"""Exact two-port intervals for a middle-layer swap."""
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

def lm(q,L):
    Dq=sq(q);x=mul(Dq,r(L));e=exp(x);u=div(r(1),e)
    ch=mul(r(F(1,2)),add(e,u));sh=mul(r(F(1,2)),sub(e,u))
    return ch,div(sh,Dq),mul(sh,Dq),ch
def mm(X,Y):
    a,b,c,d=X;w,x,y,z=Y
    return add(mul(a,w),mul(b,y)),add(mul(a,x),mul(b,z)),add(mul(c,w),mul(d,y)),add(mul(c,x),mul(d,z))

def obs(seq):
    X=lm(400,F(5,24))
    for i,q in enumerate(seq):
        X=mm(lm(400+q,F(1,12)),X)
        if i<3:X=mm(lm(400,F(1,12)),X)
    a,b,c,d=mm(lm(400,F(5,24)),X)
    return div(a,b),div(d,b),div(r(1),b)
A=obs((1,2,3,4));B=obs((1,3,2,4))
rel=div(sub(A[2],B[2]),B[2])
def inside(x,a,b):
    lo,hi=[F(p,D) for p in x]
    assert F(a)<lo<hi<F(b),(float(lo),float(hi))
inside(rel,"3.8e-8","3.9e-8")
for i in (0,1):
    v=sub(A[i],B[i])
    assert max(abs(F(t,D)) for t in v)<F("2e-8")
print("middle-layer swap fractional through difference in (3.8e-8,3.9e-8)")
print("both absolute face-admittance differences are less than 2e-8")
