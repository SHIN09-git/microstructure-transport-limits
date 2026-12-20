from fractions import Fraction as F
for l,m in [(F(1),F(2)),(F(3),F(5)),(F(-1,2),F(1))]:
 for k in [F(1,3),F(1),F(12)]:
    r=1/(l+2*m)
    R=r/(2*k)
    c=1/(2*m*k*(1-2*m*k*R))
    assert c==(l+2*m)/(2*m*k*(l+m))
    P=-2*m*k*c
    U=(-1-P)/(2*m*k)
    assert c+U==-P*(R+1/(2*m*k))
    d=-r*r/(1-2*m*k*R)**2
    assert d==-1/(l+m)**2
print('exact nonlinear constant-shear compliance and first-variation consistency: PASS')
