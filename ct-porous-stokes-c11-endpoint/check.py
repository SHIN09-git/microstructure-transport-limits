from fractions import Fraction as F
from math import factorial
def avgpow(n):return F(factorial(n),2**(n+1))
# For ψ(s)=s exp(-s), integrated gradient energy of the longitudinal
# Stokes tangential mode; the transverse comparator is exp(-s).
assert 4*avgpow(2)-8*avgpow(1)+6*avgpow(0)==2
assert 2*avgpow(0)==1
print('flat Stokes mode energy longitudinal/transverse 2 1')
for m in range(6,45):
    h=F(1,2**m)
    rr=[F(1,2**j) for j in range(m+1) if F(1,2**j)>=16*h]
    assert rr[-1]>=16*h and rr[-1]<32*h
    assert sum(h*h/r for r in rr)+rr[-1]<33*h
print('exact endpoint scale checks',39)
print('PASS')
