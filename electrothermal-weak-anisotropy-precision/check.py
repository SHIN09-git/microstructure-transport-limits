from fractions import Fraction as F
from math import prod
for m in range(2,8):
 z=list(map(F,range(m)))
 v=[1/prod(x-y for y in z if y!=x) for x in z]
 assert all(sum(c*x**k for c,x in zip(v,z))==0 for k in range(m-1))
 assert sum(c*x**(m-1) for c,x in zip(v,z))==1
 for delta in map(F,('1/10','1/31','1/200')):
  for s in map(F,(0,1,5)):
   a=F(2)+s
   e=sum(c/(a+delta*x) for c,x in zip(v,z))
   assert e==(-delta)**(m-1)/prod(a+delta*x for x in z)
 print('pairs',m,'matched moments',m-2,'readout splitting exponent',m-1)
print('PASS')
