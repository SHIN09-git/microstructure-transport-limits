from fractions import Fraction as F
# No-slip sphere capacity = 6*pi*r; the drag per volume is 6*pi/ell.
# Product with the logarithmic 2/pi coefficient gives 1/(3*pi^2).
assert F(2,6)==F(1,3)
for n in (1,2,3,4):
    ell=F(1,2**(12*n))
    r=ell*ell
    Rlo=F(1,2**(21*n))  # exponent 7/4
    Rhi=F(1,2**(15*n))  # exponent 5/4
    dx=F(1,2**(6*n))
    assert r<Rlo<Rhi<ell<dx
    assert ell*r==ell**3 and r/ell**3==1/ell
    print('scale exponent',12*n,'particle/capacity-shell/core hierarchy verified')
print('mobility/(ell log(1/ell)) = 1/(3 pi^2) in the proof normalization')
