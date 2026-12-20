from fractions import Fraction as F
# Normalize graph resistance pi/2 to p=2 for a rational diagnostic.
p=F(2); G=F(3)
for lam in (F(1,100),F(1,2),F(1),F(5),F(100)):
    d=p/(p+G/lam)
    r=p*(1-d)**2+G/lam*d*d
    assert r==1/(1/p+lam/G)
    print('lambda',lam,'inner jump share',d,'mobility',1/r)
