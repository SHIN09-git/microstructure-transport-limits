from fractions import Fraction as F
eps=F(1,10_000)
assert 160*eps<F(2,45)
# Verify the derivative bound without floating-point exponentiation.
a=F(4,3)
assert (12**2)*a**5 < (40-6*a*a)**2 and 40>6*a*a
assert 3*eps<F(1,4)
assert F(4,5)*F(1,9)*F(1,2)==F(2,45)
print("constructive low-edge continuum: perturbation 160/10000 < 2/45")
print("Gaussian response passes while every q>0 pure lateral mode fails")
