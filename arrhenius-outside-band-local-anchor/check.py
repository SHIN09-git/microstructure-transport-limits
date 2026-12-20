from fractions import Fraction as F
z0=F(1,3); r=F(1,4); y=F(2,3)
for m in [1,2,4,8]:
    S=y**m+(r*r/y)**m
    Pprime=z0*z0*S
    assert (z0*z0*y**m)<Pprime<2*z0*z0*y**m
    # Unanchored differentiation has the extra factor m in the leading F^m term.
    ratio=m*(y**m-(r*r/y)**m)/S
    assert 0<ratio<m
    print(m, "normalized unanchored/anchored",float(ratio))
# Derivative of Blaschke factor at z0.
Bp=1/(1-z0*z0)
assert Bp==F(9,8)
print("local value anchor and pole-free division checks pass")
