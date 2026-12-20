from fractions import Fraction as F
for r in (0,1,2,3):
    a=F(1)/max(F(1)+r+F(1,2),F(7,4))
    z=F(1)/max(F(1)+r+F(3,2),F(7,4))
    assert z<=a
    print(f's=1, {r} known filters: amplitude {a}, slew {z}')
# tau_1*omega=1 and tau_2*omega=2: (1+i)(1+2i)=-1+3i, squared gain denominator is 10.
real=1-1*2; imag=1+2
assert F(1,real*real+imag*imag)==F(1,10)
print('two known first-order filters: squared gain 1/10 in illustrative harmonic')
