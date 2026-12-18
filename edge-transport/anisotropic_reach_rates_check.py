"""Two phases agree on e's quadratic energy but have different currents."""
from fractions import Fraction as F
A0=((F(2),F(0)),(F(0),F(1)))
A1=((F(2),F(1)),(F(1),F(1)))
# e=(1,0), laminate normal (0,1), normals and tangential scalars below.
t0,t1=A0[0][0],A1[0][0]
b0,b1=A0[1][0],A1[1][0]
a0,a1=A0[1][1],A1[1][1]
assert t0==t1 and b0!=b1
for p in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
    R=(1-p)/a0+p/a1
    vol=(1-p)*b0/a0+p*b1/a1
    exact=(1-p)*(t0-b0*b0/a0)+p*(t1-b1*b1/a1)+vol*vol/R
    assert exact==2-p+p*p
    print(p,"exact laminate energy",exact,"shape weight",2*p-1)
