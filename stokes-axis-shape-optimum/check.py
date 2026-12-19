from fractions import Fraction as F

# Dimensionless u=a/s, sigma=phi/s; factor B0=8/s³.
b=lambda u: F(1,u*u) if u<=1 else F(3,2*u**3+1)
bprime=lambda u: -F(2,u**3) if u<=1 else -18*u*u/(2*u**3+1)**2
assert b(F(1))==1==F(3,2+1)
assert bprime(F(1))==-2==F(-18,9)
for denom in range(1,30):
 for num in range(1,denom+1):
  sigma=F(num,denom)
  for j in range(1,201):
   u=F(j,100)
   tangent=3/sigma**2-2*u/sigma**3
   assert b(u)>=tangent
   assert (b(u)==tangent)==(u==sigma)
   if u<=1:
    t=u/sigma
    assert sigma*sigma*(b(u)-tangent)==(t-1)**2*(2*t+1)/t**2
   else:
    # Numerator of second derivative of 3/(2u³+1).
    assert 36*u*(4*u**3-1)>0
assert F(3,2) < F(3)-1 # pi>3 establishes safe tangent after middle interval
d=F(1,2)
ratio=1/((1/(1-d)**2+1/(1+d)**2)/2)
assert ratio==F(9,20)==(1-d*d)**2/(1+d*d)
print("normalized formula, rational tangent grid, and two-level example PASS")
print("profile-only upper / equal-volume circle upper = 9/20")
