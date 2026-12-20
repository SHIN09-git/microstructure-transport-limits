from fractions import Fraction as F
# Exact sech/tanh when exp(-q rho) is rational.
s=lambda x:2*x/(1+x*x)
t=lambda x:(1-x*x)/(1+x*x)
for k in (1,2,4,8,16):
    z=F(1,2**k)
    # Passive, non-diagonal bottom matrix plus collar diagonal.
    a=1+t(F(1,2)); b=2+k*t(z); r=F(1,3); d=a*b-r*r
    assert d>0
    M01=-r/d
    cross=s(F(1,2))*M01*s(z)
    high=s(z)**2*a/d
    assert abs(cross)<4*z and 0<high<4*z*z
    print(k,"exact nonzero off-diagonal with one exponential, high block with two")
print("PASS")
