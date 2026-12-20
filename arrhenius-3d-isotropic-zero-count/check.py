from fractions import Fraction as F
for d in [2,3,4,12]:
    f=F(1,2)
    slope=8*f*(1-f)*(1-F(2,d))
    assert (slope==0)==(d==2)
    print(d,slope)
r,R,s=F(3,4),F(7,8),F(1,2)
q=r/R; b=(q+s)/(1+q*s); B=1+2*(1+R*R)/(1-R*R)
assert b==F(19,20) and B==F(241,15)
c=2*s*R*F(1,3)
assert c*(1-F(1,4)**2)>=F(1,4)
assert 4*B*b**82<1<=4*B*b**81
assert F(1,2)-32*F(13,3)/1024>F(1,4)
print("uniform 3D bound",81)
print("equal-contrast local monotonicity certificate passed")
