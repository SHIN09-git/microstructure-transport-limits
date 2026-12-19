from fractions import Fraction as F

# Volume integration on a flat pore slab z in [0,h].  ψ=z(h-z)/2.
for h in (F(1,9),F(2,5),F(4,5)):
    integ = h**3/4-h**3/6
    energ = h**3/4-h**3/2+h**3/3
    assert integ==energ==h**3/12
    # Qzz=T and Qxx=Qyy=0; Stokes translations tangent to slab agree with scalar.
    assert 2*integ==h**3/6
print('exact flat-slab torsion and rank-two trace constants')

# Units π=1 for dimensionless coefficient algebra, not a numerical substitution.
a=F(1,4)
tor_per_pi=a**4/8
strip=1-2*a
residual_per_pi4=strip**2*tor_per_pi**2/4
assert tor_per_pi==F(1,2048) and residual_per_pi4==F(1,67108864)
assert F(2,3)*F(1,4)==F(1,6)
print('strict embedded-pipe R lower: π^4/67108864; dilute sphere coefficient follows 2/(3*4πr)')

# Check exponents in the coarse concentration argument.
assert -F(1)+F(4,3)==F(1,3)
assert 1+F(3,4)*(-F(4,3))==0
assert F(3,4)/2==F(3,8)
print('corridor and Fraenkel-stability exponents consistent; not a PDE proof replay')
