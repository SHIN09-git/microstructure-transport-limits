from collections import Counter
from itertools import product
from fractions import Fraction as F
temps=(F(1,3),F(2,3),F(3,4),F(5,4),F(3,2))
def make(parity):
 out=[]
 for s in product(range(2),repeat=len(temps)):
  if sum(s)%2==parity:
   out.append((sum(v*(1<<i)*b for i,(v,b) in enumerate(zip(s,temps))),
               sum(v*(1<<i) for i,v in enumerate(s))))
 return out
a,b=make(0),make(1)
assert not set(a)&set(b) and len(a)==len(b)==16
assert all(sum(t[i] for t in a)==sum(t[i] for t in b) for i in range(2))
def proj(s,t):return Counter(x-t*y for x,y in s)
assert all(proj(a,t)==proj(b,t) for t in temps)
assert proj(a,F(4))!=proj(b,F(4))
print('16 disjoint activation/prefactor points per family; common barycenter')
print('complete projection agreement at:',*temps)
print('strict separation on reciprocal-temperature control: 4')
print('PASS')
