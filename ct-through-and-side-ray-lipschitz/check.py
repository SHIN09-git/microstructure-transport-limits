from fractions import Fraction as F
U=F(1,8)
for slope in [F(-1,2),F(0),F(1,2)]:
  for s in [F(1,8),F(1,4),F(1,2),F(5,8)]:
    H0=F(1,2)
    z=(H0-U*s*slope)/(1-U*slope)
    x=U*(z-s)
    assert (x>0)==(s<H0)
    assert -U/(1-U*slope)*(slope-1/U)==1
a,b=F(1,3),F(2,3)
masses=(F(1),F(-1))
for z,expected in [(F(1,4),0),(F(1,2),-1),(F(3,4),0)]:
    assert sum(w for h,w in zip((a,b),masses) if h>z)==expected
print('side-entry cutoff and Jacobian checks',12)
print('zero-total flat null direction detected by side tail')
print('PASS')
