from fractions import Fraction as F
from math import comb,factorial

def beta4(x):
    return sum(((-1)**j*comb(8,j)*max(F(0),x+4-j)**7 for j in range(9)),F(0))/factorial(7)

I=beta4(F(0))
assert I==F(151,315) and I**-3<10
assert F(1)-F(22,7)**2/96>F(89,100)
assert F(89,100)**24/I**3>F(1,4)
assert 3*F(3)/256>F(1,32)
A=20*F(22,7)+320*F(22,7)*F(16,15)+8*F(22,7)*4**5/F(16**4)
assert A<1200
for k in range(41):
    x=F(k,10); w=beta4(x)/I
    assert 0<=w<=1 and w==beta4(-x)/I
assert beta4(F(5))==0
print("8th-order sinc normalizer:",I)
print("plane slope > 1/32; tangent error coefficient <",float(A))
# A deliberately conservative normalized three-dimensional arithmetic illustration.
rho=F(1,8); h=F(1,2**25); eps=F(1,2**126)
M=(8/h+1)**3
E=M*eps
zeta0=1200*h/rho+E
delta=128*h*zeta0
assert delta/h<F(1,8) and delta<rho/64
print("example h",float(h),"error budget E",float(E),"offset delta",float(delta))
print("example M is order 2^84, not an instrument design")
