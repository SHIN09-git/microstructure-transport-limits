"""Rational curvature-elasticity comparison across both backing conditions."""
from fractions import Fraction as F
from math import factorial
from bisect import bisect_left,bisect_right
from functools import lru_cache
K=80
tail=F(1,10**22)
assert 2*14**81*81**2*10**22 < factorial(81)
assert F(14**2*83**2,82*83*81**2)<F(1,2)
def series(start,coeff):
    return [F(coeff(k),factorial(k)) for k in range(start,K+1,2)]
h=series(1,lambda k:1) # sinh t/t
am=series(3,lambda k:1) # (sinh t-t)/t³
rp=h.copy();rp[0]=2 # (sinh t+t)/t
Ag=series(6,lambda k:2**(k-1)+2*k-k*k)
Rg=series(4,lambda k:2**(k-1)+k*k-2*k)
An=series(10,lambda k:2**(k-3)*(k*k-11*k+12)+k*k*(k-2))
Rn=series(4,lambda k:2**(k-3)*(-k*k+11*k-12)+k*k*(k-2))
def poly(c,t,s):
    a=F(0)
    for x in reversed(c):
        a=a*t+(max(0,x) if s else min(0,x))
    return a
def bound(c,a,b):
    l=poly(c,a*a,1)+poly(c,b*b,0)-tail
    u=poly(c,b*b,1)+poly(c,a*a,0)+tail
    return l,u
@lru_cache(None)
def Rg_at(t):
    p,q=bound(Rg,t,t);l,r=bound(rp,t,t)
    return t*t*p/r**2,t*t*q/l**2
@lru_cache(None)
def Ag_at(t):
    p,q=bound(Ag,t,t);l,r=bound(am,t,t)
    return p/r**2,q/l**2
def AL(a,b):
    _,x=bound(h,a,b);_,y=bound(An,a,b);z,_=bound(am,a,b)
    return x*y/z**4
def RL(a,b):
    x,_=bound(h,a,b);y,_=bound(Rn,a,b);_,z=bound(rp,a,b)
    assert y>0
    return a*a*x*y/z**4
rs=[F(i,500) for i in range(825,1726)]
R=[Rg_at(t) for t in rs]
assert R[0][1]<F(2,5)<1<R[-1][0]
assert all(x[1]<y[0] for x,y in zip(R,R[1:]))
LL=[l for l,u in R];UU=[u for l,u in R]
n=0
for j in range(350):
    a,b=F(j,50),F(j+1,50)
    v=Ag_at(a)[0];w=Ag_at(b)[1]
    i=bisect_left(UU,v)-1
    k=bisect_right(LL,w)
    assert 0<=i<k<len(rs)
    assert RL(rs[i],rs[k])>AL(a,b)
    n+=1
assert n==350
assert all(RL(x,y)>F(3,10) for x,y in zip(rs,rs[1:]))
# For absorbing t>=7, 1/sinh t <= 2.01 exp(-t), coth t<=1.001.
# Polynomial factors times their exponentials decrease after 7.
# With e^7>1090, the following coarse bound is sufficient.
assert sum(F(7)**i/factorial(i) for i in range(31))>1090
z=F(201,100*1090)
tail_L=F(7)*((49-35+3)*z+(F(1001,1000)*49+343)*z*z+98*z**3)/(1-7*z)**4
assert tail_L<F(3,10)
print("350 exact absorbing-curvature intervals: matching reflecting logarithmic slope strictly larger")
print("reflecting compact-cover and absorbing high-argument tail both certify threshold 3/10")
print("cross-backing affine inversion has one curvature crossing at most")
