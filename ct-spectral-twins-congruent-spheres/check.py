from collections import Counter
from fractions import Fraction as F
A=(0,1,4,10,12,17);B=(0,1,8,11,13,17)
assert Counter(x-y for x in A for y in A)==Counter(x-y for x in B for y in B)
def C(points):
 return sum(sum(F(1,abs(x-y)**3) for y in points if y!=x)**2 for x in points)
r=C(A)-C(B)
assert r==F(614050367258482703,7153229866438656000)>0
for k in (F(0),F(1,5),F(1,2),F(4)):
    mu1=3*(1-k)/(2+k)
    moment_per_pi=F(4,3)*mu1
    internal=1+mu1/3
    assert internal==3/(2+k)
    assert moment_per_pi==-F(4,3)*(k-1)*internal
print('all signed center differences match exactly')
print('positive row-square separation',r)
print('dipole and exact mean-flux coefficients match at four contrasts')
print('PASS')
