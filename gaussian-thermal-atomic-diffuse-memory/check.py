from fractions import Fraction as F
eps=F(1,10_000); delta=3*eps
assert delta<F(1,4)
assert 72*delta<F(1,9)
# at x=1 and x=2 the trace integrands reduce to a line with integral 1/2 in absolute value.
assert 2*(2-1)-F(2**2-1**2,2)==F(1,2)
assert F(2**2-1**2,2)-(2-1)==F(1,2)
# On [1,2], g=1/4-(r-3/2)^2 and maximal slope magnitude is 1.
assert F(1,4)-(F(1)-F(3,2))**2==0
assert F(1,4)-(F(2)-F(3,2))**2==0
print("Gaussian baseline margin >1/9 exceeds certified diffuse error <=216/10000")
print("zero-ended density trace endpoint integrals are +1/2 and -1/2")
