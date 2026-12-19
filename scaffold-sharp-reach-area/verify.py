from fractions import Fraction as F
eps,r=F(1,100),F(1,100000)
rho=r/8
M=eps/(8*r)
assert M>=8 and r<=eps/64
rise_lo=2*r*M
rise_hi=2*r+4*r*M
assert rise_lo==eps/4 and rise_hi==eps/2+2*r<eps
J=F(1,10)//(8*r)
rough_area_lower=2*J*(2*rise_lo)*F(999,1000)
assert rough_area_lower>12
assert F(1,4)+2*F(1,1000)<F(1,3)
a=F(4) # estimate |n dot chord| <= a |chord|^2 / r
assert 1/(2*a)==F(1,8)
assert (2*F(1,2))*(1-F(1,2))**2==F(1,4)
print("rise stays between epsilon/4 and epsilon; normalized reach floor = r/8")
print("two-strip example with length 1/10 each: rough area lower",rough_area_lower)
print("embedded half-reach tube volume >= reach*area/4")
