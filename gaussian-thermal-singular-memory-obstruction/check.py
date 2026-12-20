from fractions import Fraction as F
for a,b in ((1,0),(1,1),(1,1000),(1000,1)):
    ma,mb=F(a,a+b),F(b,a+b)
    assert ma>0 and mb>=0 and mb/ma>=0
    assert mb/ma!=-1
# Large real parts can make Im(1/kappa) smaller than the O(|kappa|^-3/2)
# absolute error from E(w)-1, even while -Im(kappa) grows.
for n in (2,3,8,32):
    u,v=F(n**4),F(n)
    imag_recip=v/(u*u+v*v)
    assert imag_recip < 1/F(n**6)
print("positive density ratios cannot equal -1")
print("absolute error in the inverse need not control its imaginary sign")
