#!/usr/bin/env python3
from fractions import Fraction as F
def V2(r,x):
    return (5*r+1)*(x/12-x*x/180)-r*r/(1+r)
def V3(r,x):
    z=1/x-F(1,12)
    return x**3/(1+r)**2*(r**4*z**3+(-r**4/2-5*r**3/6-r*r/12)*z*z+(r**4/16+5*r**3/24+7*r*r/30+3*r/40+F(1,120))*z+17*r*r/20160+r/3360+F(1,30240))
for r in (F(1,3),F(1),F(4)):
    assert V2(r,F(3))==V2(r,F(12)) and V3(r,F(3))==V3(r,F(12))
    e=F(1,1000)
    L=(V3(r,F(3)+e)-V3(r,F(12)-e))/e
    assert L<0 and abs(L/(-81*(14*r*r+7*r+1)/1512)-1)<F(1,100)
    mid=(V3(r,F(15,2)+e)-V3(r,F(15,2)-e))/(2*e)
    assert mid>0
    assert V2(r,F(6))==V2(r,F(9)) and V3(r,F(6))!=V3(r,F(9))
    print(f'r={r}: endpoint tangents, nonzero midpoint derivative, interior complement: PASS')
w=F(1,1000); M1=F(2); M2=F(3); M3=F(5)
F1=-M1+M3*w*w;F2=-M1+M3*(2*w)**2
assert (F2-4*F1)/3==M1 and (F2-F1)/(3*w*w)==M3
assert (-(-M2*w*w))/(w*w)==M2
print('synthetic cubic Taylor extraction with two tones: exact')
