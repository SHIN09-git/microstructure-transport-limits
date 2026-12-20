from fractions import Fraction as F
from math import comb
# On [0,1] the second derivative of t^4(1-t)^4 gives both zero moments.
p=[F(0)]*9
for j in range(5): p[j+4]=F((-1)**j*comb(4,j))
for _ in range(2): p=[j*p[j] for j in range(1,len(p))]
I=lambda k:sum(v/F(j+k+1) for j,v in enumerate(p))
assert I(0)==I(1)==0
assert sum(v*F(1,2)**j for j,v in enumerate(p))!=0
# Constant E normalization: pure polynomial stress t-1/2 need not balance moment;
# verify sign of scaled curvature transform only (not full-balanced example).
for t in [F(1,10),F(3,4),F(1)]:
    A=t; B=t*t/2; C=t**3/3; D=C-B*B/A
    S0=t*t/2-t/2
    S1=t**3/3-t*t/4
    b=-(S1-B/A*S0)/D
    assert b==-1 and t*b==-t and D/t**3==F(1,12)
print("two exact moment cancellations for localized self-balanced stress")
print("signed normalized curvature and bending formulas verified")
print("PASS")
