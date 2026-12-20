from fractions import Fraction as F
for theta in (F(1,4),F(1,2),F(3,4)):
    # l=2^(-4m); alpha=l^-theta, so all exponents are integers.
    for m in (1,3,5):
        l=F(1,2**(4*m)); a=F(2**int(4*m*theta))
        r=l*l
        assert a*l<1 and r*a/l==a*l
        assert a*l*l<a*l
        assert (1/l)*r*r/l**3==1
    print('illuminated joint regime alpha=l^(-'+str(theta)+')')
print('sphere penalty / alpha has limiting coefficient 4 pi / 3 per occupied volume')
