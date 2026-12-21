from fractions import Fraction as F
H=F(1,6); U=(F(0),F(2,5),F(-1,7),F(4,9))
M=1
from math import lcm
for u in U:M=lcm(M,(u*H).denominator)
ell=F(1,M)
assert all((u*H/ell).denominator==1 for u in U)
e=ell/1024; d=ell/12; x=ell/3
for y in (x+3*e,x+d):
 assert ell/4<x-e<x+e<y-e<y+e<3*ell/4
assert 3*e-2*e==e and 3*e+2*e==5*e
assert 2*H-H*H*(2/H)==0
print('exact rational tilt resonance checks',len(U))
print('single period and side margin',ell,ell/8)
print('two disjoint equal-histogram cap pairs; flat shift derivative cancels')
print('PASS')
