"""Exact sign and two-triplet alias certificate for a reflecting reactive film."""
from fractions import Fraction as F
from math import factorial
# Derivative numerator after even Taylor coefficient * k!.
for k in (4,6,8,10):
    assert 2**(k-3)*(-k*k+11*k-12)+k*k*(k-2)>0
# For all even k >=12, k*k-11*k+12 >= k*k/6
# (value and forward difference of the difference polynomial are >=0 at 12).
assert 5*12*12-66*12+72==0
assert 10*12+5-66>0
assert 2**(12-3)>6*(12-2)
# Relative growth 4 vs (k)/(k-2) on even k makes last inequality permanent.

N=80
def ex(x):
    s=F(1);t=F(1)
    assert 0<=x<N+2
    for j in range(1,N+1):t*=x/j;s+=t
    return s,s+t*x/(N+1)/(1-x/(N+2))

def g(x): # x tanh x
    a,b=ex(2*x)
    return x*(a-1)/(a+1),x*(b-1)/(b+1)

def inv(y):
    a,b=F(0),y+1
    for _ in range(38):
        x=(a+b)/2; l,h=g(x)
        if h<y:a=x
        elif l>y:b=x
        else:raise AssertionError("increase precision")
    return a*a,b*b

def sign(t):
    p,q,r=[inv(x*t) for x in (F(1),F(2),F(18,5))]
    return r[0]-4*q[1]+3*p[0],r[1]-4*q[0]+3*p[1]
def ninth(lo,hi):
    al,bl=inv(lo),inv(2*lo)
    ah,bh=inv(hi),inv(2*hi)
    v0,v1=9*bl[0]-8*ah[1],9*bh[1]-8*al[0]
    def sq(v,upper):
        a,b=F(0),v+1
        for _ in range(40):
            t=(a+b)/2
            if t*t<v:a=t
            else:b=t
        return b if upper else a
    return g(sq(v0,False))[0]/hi,g(sq(v1,True))[1]/lo
L=[tuple(map(F,("0.8492","0.8494"))),tuple(map(F,("2.8262","2.8266")))]
assert sign(L[0][0])[1]<0<sign(L[0][1])[0]
assert sign(L[1][1])[1]<0<sign(L[1][0])[0]
m,n=[ninth(*t) for t in L]
assert F("5.23")<m[0]<m[1]<F("5.24")
assert F("5.27")<n[0]<n[1]<F("5.29")
print("curvature derivative numerator Taylor signs: + + + + then strictly negative")
print("exact target (1,2,18/5) at modes (0,1,4) has two disjoint continuous root brackets")
print("their lambda=9 outputs are separated: (5.23,5.24) versus (5.27,5.29)")
