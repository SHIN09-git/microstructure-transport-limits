"""Exact order and separation checks for sample positions, no PDE fit."""
from fractions import Fraction as F
a,b=F(3),F(6)
for x in (F(-1),F(0),F(1)):
    for z in (F(-1),F(0),F(1)):
        assert 0<a+x-z<b+x-z
        assert (a+x-z)**-3>(b+x-z)**-3
for n in (4,8,12):
    ell=F(1,2**n)
    t=ell**2
    delta=t*ell**2
    shift=t*t*ell
    assert shift**4==delta**5
    assert t*t*ell**4<shift
    print(ell,"phase scale",delta,"transport scale",shift)
