from fractions import Fraction as F
for tau in (F(101,100),F(3),F(699,100)):
 assert 1-tau<0 and (tau-7)/2<0
 assert (2*tau+2)*(3-tau)-8==-2*(tau-1)**2<0
assert 7*3==21 and 6*3==18 and (7+1)*3==24
assert all((s**7>0)==(s>0) for s in (-3,-1,1,2))
print('two negative transverse factors, two negative axial shear factors, and one opposite-sign normal pair')
print('seven-step inertia survives odd power and positive congruences')
print('PASS')
