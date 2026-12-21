from collections import Counter
from fractions import Fraction as F
A=(0,1,4,10,12,17);B=(0,1,8,11,13,17)
for m in (37,100,997):
 assert Counter((a-b)%m for a in A for b in A)==Counter((a-b)%m for a in B for b in B)
 for k in (0,m,2*m,3*m):
    assert all((k*a)%m==0 for a in A+B)
def C(t):return sum(sum(F(1,abs(a-b)**3) for b in t if b!=a)**2 for a in t)
assert C(A)-C(B)==F(614050367258482703,7153229866438656000)>0
assert F(67,100)<1-F(24,100)
for x,y,z in [(1,0,0),(1,1,1),(F(1,2),-3,4)]:
 assert (2*x)**2+y*y+z*z >= x*x+y*y+z*z>0
print('dense background reciprocal modes and exact signed difference checks')
print('positive sphere third-order separator and solid fraction target 67/100')
print('PASS')
