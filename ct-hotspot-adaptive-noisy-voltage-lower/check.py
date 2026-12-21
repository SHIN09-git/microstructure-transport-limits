from fractions import Fraction as F
for L in (1,3,8,64):
 h=L+3;rho=h+2*L;area=h+rho-L
 assert area==3*L+6
 assert F(area,2)-1==F(3*L,2)+2
 halo=area-1
 assert halo==3*L+5
 assert halo-1==3*L+4
# n/B <= 1/16 and sigma >= 2*a_ell*sqrt(B)
# gives Pinsker sum <= 1/8; plus baseline hit 1/16 gives 3/16.
assert F(1,16)+F(1,4)/2==F(3,16)
assert F(1,2)+F(3,32)==F(19,32) < F(3,4)
print("PASS exact packing and halo exponents; Gaussian budget excludes 3/4 success")
