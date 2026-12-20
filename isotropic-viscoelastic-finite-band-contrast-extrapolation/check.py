from fractions import Fraction as F
from math import sqrt, log
# Rodrigues moments for P4 and even powers.
p4={4:F(35,8),2:-F(30,8),0:F(3,8)}
I=lambda j:sum(c/F(1+k+2*j) for k,c in p4.items())
assert I(0)==I(1)==0 and all(I(j)>0 for j in range(2,12))
b=.25; x=.5
def rho(y): return y+sqrt(y*y-1)
upper=1-log(rho(2*x/b-1))/log(rho(2/b-1))
lower=log(rho(1/sqrt(x))**2)/log(rho(1/sqrt(b))**2)
assert .32<upper<.34 and .66<lower<.68
print("verified zero and positive moments; upper exponent ~0.33, lower power ~0.67")
