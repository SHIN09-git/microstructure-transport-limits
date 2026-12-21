"""Exact two-port intervals for a buried reaction increment."""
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
def obs(mu):
    M=mm(lm(400,F(3,20)),mm(lm(mu,F(3,20)),lm(400,F(7,10))))
    a,b,c,d=M
    return div(a,b),div(d,b),div(r(1),b)
r0=obs(400);r1=obs(401)
front,back=[sub(r1[i],r0[i]) for i in (0,1)]
t_rel=div(sub(r0[2],r1[2]),r0[2])
t_abs=sub(r0[2],r1[2])
def assert_contains(x,a,b):
    assert F(a)<F(x[0],D)<F(x[1],D)<F(b),list(map(lambda z:float(F(z,D)),x))
assert_contains(front,"1.7e-14","1.8e-14")
assert_contains(back,"6.1e-5","6.3e-5")
assert_contains(t_rel,".0037",".0038")
assert_contains(t_abs,"3.0e-10","3.2e-10")
print("front change (1.7e-14,1.8e-14); back change (6.1e-5,6.3e-5)")
print("through-channel fractional change (.0037,.0038), absolute change (3.0e-10,3.2e-10)")
