from fractions import Fraction as F
for n in (1,2,4,8,16):
    x=F(1,2**(2*n)) # exp(-2 q rho) with q rho = n log 2
    d=(1-x)/(1+x); u=(1+x)/(1-x)
    assert d<1<u and u-d==4*x/(1-x*x)
    # A positive block with the admissible high-zone quadratic value:
    Bxx=F(2); Byy=u-d; Bxy=F(1,2**n)
    assert Bxy**2<=Bxx*Byy
    assert Bxy**2+Byy**2<=(Bxx+Byy)*Byy
    print(n,"exact collar bracket and square-root high-to-all bound")
print("PASS")
