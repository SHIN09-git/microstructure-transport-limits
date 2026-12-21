"""Exact exponent checks for quartic response at the matched-tensor junction."""
from fractions import Fraction as F
def at(x,n):
    a=sum((-1)**j * x**(2*j+1)/F(2*j+1) for j in range(n))
    b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(a,b),max(a,b)
a,b=at(F(1,5),20);c,d=at(F(1,239),8)
pl,ph=16*a-4*d,16*b-4*c
gl,gh=4*a/ph,4*b/pl
ql,qh=1-gh,1-gl
assert F(".251")<gl<gh<F(".252")
assert F("2.67")<2/qh<2/ql<F("2.68")
assert F(".335")<gl/qh<gh/ql<F(".337")
for p in (F(3),F(4),F(9,2)):
    for q in (ql,qh):
        assert 1+(2-p*q)/((p-2)*q)==2*(1-q)/((p-2)*q)
print("K=25: gamma in (.251,.252), critical p in (2.67,2.68)")
print("quartic nonlinear correction exponent in (.335,.337)")
print("exact identity of the corner-cutoff and nonlinear energy exponents")
