from fractions import Fraction as F
k=F(3,5); a=F(1,3)
assert k-2*a+k*a*a==0
def obj(x): return x*(k-x)/(1-k*x)
assert obj(a)>max(obj(F(1,4)),obj(F(2,5)))
nodes=(F(0),a,k)
star=F(3,4)
b=lambda z,x:(z-x)/(1-z*x)
def prod(vs):
    ans=F(1)
    for x in vs: ans*=x
    return ans
B=prod(b(star,x) for x in nodes)
coef=[B/((star-x)*prod(b(x,y) for y in nodes if y!=x)/(1-x*x)) for x in nodes]
# A numerator of degree at most 2 over the common Blaschke denominator is exactly reproduced.
den=lambda z:prod(1-z*x for x in nodes)
g=lambda z:(1+z+z*z)/den(z)
assert sum(c*g(x) for c,x in zip(coef,nodes))==g(star)
print("exact three-node Fekete middle 1/3 and rational interpolation identity")
