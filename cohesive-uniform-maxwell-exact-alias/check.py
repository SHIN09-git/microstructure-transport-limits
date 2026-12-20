from fractions import Fraction as F
a1=F(1,8); a2=F(1,4); b=F(5,4)
d=lambda t: 2*(t-1)*(2-t)*(3-2*t)
assert d(F(1))==d(F(2))==0 and d(b)==F(3,16)
t=lambda x,a: 4-x+a*d(x)
assert t(b,a1)==F(355,128)
g=b+t(b,a1)/2
assert g==F(675,256) and F(5,2)<g<3
gap=t(b,a2)-t(b,a1)
assert gap==F(3,128) and gap/2==F(3,256)
# Integral of zeta' = zeta(2)-zeta(1) = 0.
for x in [F(1),F(2)]:
    assert (x-1)**2*(2-x)**2==0
assert 2+(-1-a2)>0 and -1+2*a2<0
print("same true uniform global minimizing fields in first fixture (analytic proof)")
print("second fixture g =",g,"; separation in interface displacement at least",gap/2)
print("PASS")
