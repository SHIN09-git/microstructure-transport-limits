from fractions import Fraction as F
f=F(1,2); ell=F(1,4); q=F(15,46)
def h1(z):
    a=(1-z)/(1+z); p=ell*(ell+f)
    return (1-a*f-a*a*p)/(1+a*f-a*a*p)
def h2(z):
    a=(1-z)/(1+z)
    return z*(1-a*a*q+a*(1-f))/(1-a*a*q-a*(1-f))
assert h1(F(1,2))==h2(F(1,2))==F(39,55)
assert (h1(F(1,3)),h2(F(1,3)))==(F(45,77),F(215,369))
assert F(45,77)!=F(215,369)
print("exact matched isotropic reading 39/55 at 1/2; distinct predictions at 1/3")
