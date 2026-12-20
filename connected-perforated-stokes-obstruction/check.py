from fractions import Fraction as F
# Let h=m^(-4), r=m^(-7)=h^(7/4); m integer.
for m in (2,4,8,16,32):
    h=F(1,m**4);r=F(1,m**7)
    assert r<h
    area=r*r/h**3
    vol=r**3/h**3
    flow=h**3/r
    assert area==F(1,m*m) and vol==F(1,m**9) and flow==F(1,m**5)
    print(m,"area perturbation factor",area,"volume perturbation factor",vol,"permeability scale",flow)
print("scalings only; matching the two geometric invariants uses the proven nondegenerate variation")
