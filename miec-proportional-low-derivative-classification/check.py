#!/usr/bin/env python3
from fractions import Fraction as F
def integral(a,b):return sum(x*y/F(i+j+1) for i,x in enumerate(a) for j,y in enumerate(b))
for r in (F(0),F(1,5),F(1),F(3)):
    for t in (F(0),F(1,2),F(2,5),F(1,3)):
        a=(F(1,6)-t/2+(1-t)*r*(F(1,2)-t))/(1+r)
        p=(t*r*a,a,t/2,-F(1,6));v=(-t,F(1))
        z=(t-F(1,2))**2;X=1/(z+F(1,12))
        J2=integral(v,p);J3=integral(p,p)
        assert X**2*J2==(5*r+1)*(X/12-X*X/180)-r*r/(1+r)
        num=lambda z: r**4*z**3+(-r**4/2-5*r**3/6-r*r/12)*z*z+(r**4/16+5*r**3/24+7*r*r/30+3*r/40+F(1,120))*z+17*r*r/20160+r/3360+F(1,30240)
        assert (1+r)**2*J3==num(z)
        for X in (F(3),F(6),F(9),F(12),F(8)):
            Y=15-X
            b=lambda xx:xx**3*num(1/xx-F(1,12))/(1+r)**2
            assert b(X)-b(Y)==(12-X)*(X-3)*(2*X-15)*(14*r*r+7*r+1)/1512
    print(f'Lambda/H={r}: rational Green integrals and involution identity PASS')
print('first and second derivatives have interior aliases; third removes all except ideal/symmetric pair')
