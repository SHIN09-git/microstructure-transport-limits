from fractions import Fraction as F
from math import comb
e=F(1,4)
ta=e*e/2;ti=e*e/2-e**3/3+e**4/12
A=4-2*ta;I=4-4*ta
J=F(4,3)-2*ti;Ji=F(4,3)-4*ti
mA=J/A;mU=F(1,3);mI=Ji/I
assert mU>mA>mI
assert (4*mU+I*mI)/(4+I)==mA
assert (4*mU*mU+I*mI*mI)/(4+I)>mA*mA
for n in range(2,31):
    s=F(0);d=F(0)
    for j in range(n):
       s+=F((-1)**j*comb(n,j),2**(n-1))
       d+=abs(s)
    assert d==1
print('exact two-shape fourth-moment separation and binomial CDF-gap identities: PASS')
