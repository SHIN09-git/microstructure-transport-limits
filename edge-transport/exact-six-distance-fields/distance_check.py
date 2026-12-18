from fractions import Fraction as F
rho=F(1,10000)
# Body after a short score shell: chosen coarse conservative brackets.
a0=F(49,100);a1=F(99,200)
assert F(87,100)-a0+5*rho<F(39,100)
assert a1+5*rho<F(497,1000)
assert F(497,1000)<F(1,2)-F(6,5)*rho
# Envelope stops before the throat distance; the cap has transverse slack.
t=rho/100
assert F(11,2)*rho-t>5*rho
assert F(27,20)*rho>F(6,5)*rho+t
assert F(81,50)<F(7,4)
print("Transverse other-cell disqualification: both local common distances <1/2-1.2*rho.")
print("Axial disqualification: common cap covers enlarged variable footprint and the low throat lies closer.")
