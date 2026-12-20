from fractions import Fraction as F
a=F(1,16); t=(F(1),F(3),F(8))
for z in (F(0), F(1,100), F(100)):
    h=[z*(x-a)+a*(1+z)/(x+1-a) for x in t]
    m1=(h[1]-h[0])/(t[1]-t[0]); m2=(h[2]-h[1])/(t[2]-t[1])
    assert m2>m1
    if z==0: assert m2<0
print("exact convex phase feature: three contact regimes, subcritical spatial mode")
