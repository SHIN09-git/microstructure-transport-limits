from fractions import Fraction as F
sig,c,eps,R=F(2),F(8),F(5),F(3,5)
E=-1/(eps*R)
base=E*E*sig/c
for jac in (F(1,2),F(1),F(3),F(8,3)):
    Ep=-1/(eps*jac*R)
    assert Ep*Ep*(sig*jac)/(c/jac)==base
assert base==F(1,36)
print("surface boundary multiplier 1/36 invariant under four coordinate scales")
