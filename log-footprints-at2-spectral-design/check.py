from fractions import Fraction as Q
from itertools import product
assert 2*Q(3,4)**4<1
print("Markov base (fourth power):",2*Q(3,4)**4)
witnesses=0
for m in range(1,4):
 for q in range(2,5):
  for width in product((Q(8,7),Q(5,4),Q(11,7),Q(17,13)),repeat=m):
   seen={}
   for n in range(q**m+1):
    box=tuple(int(q*((n*b)%1)) for b in width)
    if box in seen:
     k=n-seen[box]
     assert 1<=k<=q**m
     assert all(min((k*b)%1,1-(k*b)%1)<Q(1,q) for b in width)
     witnesses+=1
     break
    seen[box]=n
   else:raise AssertionError("a box repeats")
print("Exact rational blind-mode witnesses:",witnesses)
for s in (Q(1,3),Q(1),Q(2),Q(5,2),Q(4)):
 assert s/(s+1)==1-Q(1)/(s+1)
print("Noise exponent balance: PASS")
