from math import prod
from fractions import Fraction as F
from math import factorial

def c(p,k):
    b=(2-p)*F(2*k+1,2)
    return prod(b-i for i in range(k))/F(factorial(k)*(2*k+1))

assert [c(F(3),k) for k in range(4)]==[1,F(-1,2),F(7,8),F(-33,16)]
assert c(F(4,3),4)==0
assert all(c(F(4,3),3*j)!=0 for j in range(10))
assert all(c(F(7,3),k)!=0 for k in range(20))
print('inverse Taylor coefficients and exceptional-subsequence tests pass')
z=[1,2,3,4]
v=[-1,6,-9,4]
plus=[F(1,4)+F(w,40) for w in v]
minus=[F(1,4)-F(w,40) for w in v]
assert plus != minus and min(plus+minus)>0
assert sum(plus)==sum(minus)==1
assert sum(u*t for u,t in zip(plus,z))==sum(u*t for u,t in zip(minus,z))
assert sum(u/t for u,t in zip(plus,z))==sum(u/t for u,t in zip(minus,z))
print('two distinct four-level laws agree exactly at p=2')
