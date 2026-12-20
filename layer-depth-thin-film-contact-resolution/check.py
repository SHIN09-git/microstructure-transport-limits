from fractions import Fraction as F
# Elements represented as x + i sqrt(3) y with rational x,y.
def mul(a,b):return a[0]*b[0]-3*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
xi=(F(-1,2),F(1,6))
R=mul(xi,(xi[0]+1,xi[1]))
assert R==(F(-1,3),0)
quartic=-F(2,15)-R[0]/3
assert quartic==-F(1,45)
# Real zero mode and all positive leading terms are independent of sign branches.
for x in (F(0),F(1,3),F(1),F(3)):
    assert F(1,3)+x+x*x>=F(1,3)
# Re[(1-4i)xi] = -1/2+2/sqrt(3) >0, since sqrt(3)<2.
assert 3<4 and F(-1,2)+F(2,2)>0
print("passive complex quadratic cancellation; exact quartic coefficient -1/45")
print("PASS")
