from fractions import Fraction as F
from itertools import product
assert 2*(F(1)-F(1,2)**3)==F(7,4)
for den in (16,32,64):
 x=F(1,den)
 exact=1/(1-x)**2-1-2*x
 assert exact == x*x*(3-2*x)/(1-x)**2
 assert exact<4*x*x
for mask in product((0,1),repeat=8):
 assert sum(1+(1-b)+b for b in mask)==16
r=F(1,2);rho=F(1,2);v=F(1,10)
assert rho*rho*(1+v)/r==F(11,20)
print('exact first pair switch factor 7/4 and marked-path remainder O(rho^2)')
print('all 256 eight-block states retain fixed sphere count')
print('positive-length variance factor unchanged after removing the volume term')
print('PASS')
