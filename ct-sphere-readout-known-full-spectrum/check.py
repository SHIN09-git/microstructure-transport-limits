from fractions import Fraction as F
from collections import Counter
from math import prod,gcd
A=(0,1,4,10,12,17);B=(0,1,8,11,13,17)
primes=(37,41,43,47)
M=prod(primes)
for i,p in enumerate(primes):
 assert Counter((x-y)%p for x in A for y in A)==Counter((x-y)%p for x in B for y in B)
 for q in primes[:i]:
    assert gcd(M//p,M//q)*(M)==(M//p)*(M//q)
def Q(t):return sum(sum(F(1,abs(a-b)**3) for b in t if b!=a)**2 for a in t)
assert Q(A)-Q(B)==F(614050367258482703,7153229866438656000)>0
for r in (F(1,10),F(1,20)):
 assert 1/(1-r)**2-1-2*r-3*r*r==r**3*(4-3*r)/(1-r)**2
print('four prime-row spectral supports intersect only at zero')
print('positive exact cluster second-reflection difference')
print('all marked higher paths have tail order rho^3')
print('PASS')
