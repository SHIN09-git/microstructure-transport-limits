from fractions import Fraction as F
C=F(1,4); S=F(1,8); Cp=C+S
assert (Cp+F(1,4))/(1-S)==F(5,7)<1
for x in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
    t=x*(1-x); xp=x-S*t
    for D in [F(0),F(1,8),F(1,4)]:
        assert x+(C+D)*t==xp+(Cp+D)*t
    if t==0: assert x==xp
assert F(1,2)-S*F(1,4)==F(15,32)
assert F(1,2)+C*F(1,4)==F(9,16)
assert F(1,2)-F(1,3)==F(1,6)
a1=F(3,2); a2=F(5,2); t=F(1,4); x=F(1,2)
h1=x+a1*C*t; h2=x+a2*C*t
assert (h2-h1)/((a2-a1)*t)==C
print("common actuator peak 9/16; local peaks 1/2 and 15/32; work 1/6")
print("known multiplicative, but not additive, reconfiguration fixes scalar compliance")
print("PASS")
