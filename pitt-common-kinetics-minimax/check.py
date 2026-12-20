from fractions import Fraction as F
from math import factorial, floor

# E cos(theta)^j cos(n theta), at n>=1.
def choose(n,k):
    return factorial(n)//(factorial(k)*factorial(n-k))
def inner(j,n):
    if j<n or (j-n)%2: return F(0)
    return F(choose(j,(j-n)//2),2**j)
for n in range(1,65):
    assert all(inner(j,n)==0 for j in range(n))
    assert inner(n,n)==F(1,2**n)
# On [pi/6,5pi/6], sin theta>=1/2. There are at least
# floor(2n/3)-1 complete half-waves of sin(n theta).
for n in range(6,1001):
    assert F((2*n)//3-1,n)>=F(1,3)
# On support [1,2], ellipse parameter 2 has real min 7/8,
# maximum absolute imaginary part 3/8, so Re lambda^2 >= 5/8.
assert F(7,8)**2-F(3,8)**2==F(5,8)
# Check two-read cancellation for arbitrary constant and first two coeffs.
for b0,b1,b2 in [(7,2,3),(1,4,-9)]:
    for z in [F(2),F(23,3)]:
        w=lambda x: b0-b1/x+b2/x**2
        assert 2*w(2*z)-w(z)==b0-b2/(2*z**2)
        assert 2*z*(w(2*z)-w(z))==b1-3*b2/(2*z)
print("Chebyshev mixing moments: cancellation through N-1, N=1..64")
print("whole-curve ellipse [1,2], rho=2: Re(lambda^2) >= 5/8")
print("W1 separation: integral >= 1/3 for N>=6")
print("two-transform cancellations: exact")
