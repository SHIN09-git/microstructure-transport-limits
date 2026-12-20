from fractions import Fraction as F
for q in (F(1,4),F(1),F(3),F(5)):
    for t in (F(1,7),F(1,2),F(9,10)):
        y=F(7,5)*q
        z,f=F(4,3),F(3,4)
        T=lambda x:(x+t/y)/(1+y*t*x)
        assert T(z)-T(f)==(z-f)*(1-t*t)/((1+y*t*z)*(1+y*t*f))
for rs,a,eta,rho,Q in [
    (1,1,F(1,256),F(1,4),2),
    (1,1,F(1,256),F(1,4),16),
    (1,1,F(1,256),F(1,4096),32),
    (1,1,F(1,256),0,32),
]:
    qs2=min(F(Q**2),1/eta,F(1)/(a*rs*rho) if rho else F(Q**2))
    assert rs*eta*qs2==rs*min(1,eta*Q**2,eta/(a*rs*rho) if rho else 1)
    assert qs2*rho*rho<=1
    print("candidate response scale",rs*eta*qs2)
print("PASS")
