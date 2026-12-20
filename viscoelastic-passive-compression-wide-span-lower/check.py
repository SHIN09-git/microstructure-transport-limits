from fractions import Fraction as F
R=4096
tail=F(7,2)/64/(1-F(1,R))
assert tail<F(1,16)
for K in (1,2,32,1000):
    eta=F(1,64*K)
    assert (1+2*eta)*tail+2*eta*K<F(1,8)
# e^{-1/2}>=1-1/2 and e^2>1+2+2 imply difference > 1/4.
assert F(1,2)-F(1,5)>F(1,4)
print("exact tail margin forces at least K/2 passive modes at tolerance 1/(64 K)")
