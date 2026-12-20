import math
from fractions import Fraction as F
z = F(5, 8)
previous = None
for k in range(4, 11):
    n = 2**k
    f = [math.sqrt(max(0., float(z-F(j,n)))) for j in range(n+1)]
    interp_integral = (sum(f[1:-1])+0.5*(f[0]+f[-1]))/n
    error = 2/3*float(z)**1.5-interp_integral
    assert .16 < error*n**1.5 < .22
    if previous:
        assert 2.7 < previous/error < 2.9
    previous=error
    print(f'n={n}: L1 interpolant error bounded by constants times n^(-3/2)')
# Substitute y=x+(z-x)sin(theta)^2 in A G for a unit atom at z.
for x in (0., .125, .5):
    b = float(z)-x
    q = 1000
    val = sum(2*b*math.cos((j+.5)*math.pi/(2*q))**2 for j in range(q))*math.pi/(2*q)
    assert abs(val-math.pi*b/2) < 1e-12
print('single-atom beta identity: three points agree')
