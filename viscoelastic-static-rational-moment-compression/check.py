from fractions import Fraction as F
for r in (F(1,2), F(1), F(9)):
    for sig in (F(1,3),F(2)):
        z=(r-sig)/(r+sig)
        for s in (F(1,10),F(1),F(50)):
            assert s/(s+r)==s*(1-z)/(s*(1-z)+sig*(1+z))
for l in (F(1,9),F(2),F(5)):
    beta=F(3)
    assert (1+l)/(l*(l+beta)**2)==1/(beta**2*l)-1/(beta**2*(l+beta))+(1-1/beta)/(l+beta)**2
print("exact kernel transform and a shifted static partial-fraction identity")
