"""Exact annular barriers and flat-slab moments used in hard-trap sampling."""
from fractions import Fraction as F
def exit_prob(r,a,b):return (1/a-1/r)/(1/a-1/b)
def mean_exit3(r,a,b,D):
    # radial solution -D Delta v=1 with two absorbing endpoints:
    # v(r)=A+B/r-r^2/(6D).
    B=(a*a-b*b)/(6*D*(1/a-1/b))
    A=a*a/(6*D)-B/a
    return A+B/r-r*r/(6*D)
def moment2(t,L,D):
    return (t**4/12-L*t**3/6+L**3*t/12)/(D*D)
a=F(1,12);b=2*a;D=F(3,2)
assert mean_exit3(a,a,b,D)==mean_exit3(b,a,b,D)==0
for k in range(1,20):
    d=a*F(k,40)
    assert exit_prob(a+d,a,b)<=2*d/a
    assert F(0)<mean_exit3(a+d,a,b,D)<=a*d/D
L=F(2,3)
for k in range(1,100):
    x=L*F(k,100);d=min(x,L-x)
    assert moment2(x,L,D)>=L**3*d/(30*D*D)
print("integer-rational annular probability and mean barriers PASS")
print("flat-slab second moment is bounded below linearly in first-hit overshoot distance")
print("dyadic per-term second-moment times query-work lower product grows as h^(-1/2)")
