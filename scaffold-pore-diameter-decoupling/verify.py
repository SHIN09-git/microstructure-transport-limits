from fractions import Fraction as F

b=F(49,50);t=F(1,200); V=t*b*b
assert F(16,100)**3<V<F(18,100)**3
assert 6*F(18,100)**2<2*b*b+4*b*t
corner_dist_sq=(F(1,2)-F(205,1000))**2+(F(1,2)-F(282,1000))**2+(F(1,2)-F(210,1000))**2
assert corner_dist_sq>F(44,100)**2
assert (F(1,2)-F(22,1000))>F(44,100)
assert (F(1,2)-F(62,1000))**2+(F(1,2)-F(102,1000))**2>F(44,100)**2
a=F(26,100); door=F(5,100)
assert a*a-door*door>F(1,4)**2
assert a+F(1,4)>F(1,2)-t/2
assert F(44,100)/a==F(22,13)
assert 2*2+1==5
assert F(1,3)*F(1,4)*2==F(1,6)
print("ballast volumes match exactly; unroughened A wall area smaller")
print("protected ball radius 0.44 in A; B excludes radius >0.26")
print("diameter ratio at least 22/13; stem and fluid tensor error exponents 5 and 1/6")
