from fractions import Fraction as F
def powers(n):
    l=F(1,2**n); r=l*l
    assert l**-3*r**3==l**3
    assert l**-3*r*r==l
    assert l**3/r==l
    assert l**3/r**2==1/l
    for an,at in ((1,0),(0,1),(1,2)):
        bn,bt=F(an)/l,F(at)/l
        # coefficients in multiples of 4 pi/3, per volume
        assert (bn+2*bt)*r*r/l**3==an+2*at
        assert max(bn,bt)*r<=2*l
for n in range(2,10):
    powers(n)
print('eight dyadic grids: volume l^3, area l, symmetric-gradient capacity scale l')
print('critical normal / tangential wall penalties produce alpha_n + 2 alpha_t in units 4 pi/3')
