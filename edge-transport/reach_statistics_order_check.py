"""Exact arithmetic checks of the compatible-word lower order scaling."""
from fractions import Fraction as F
for d in (3,4,5):
    for exponent in (4,7,10):
        rho=F(1,2**exponent)
        epsilon=F(1,64)
        nu=F(1,10)
        # Unit normalized mismatch scale; analytic constants are separate.
        delta=epsilon*rho**d
        k=nu//delta
        assert k*delta<=nu<(k+1)*delta
        print(d,rho,"largest k under unit coupling budget",k)
