from fractions import Fraction as F
from itertools import product
a=F(1,2)
def gate(seq,L):
 p=[F(1)]+[F(0)]*L
 for x in seq:
  q=p[:]
  for j in range(L):
   if j%2==x:
    q[j]-=a*p[j];q[j+1]+=a*p[j]
  p=q
 assert sum(p)==1 and min(p)>=0
 return p[L]
for L in range(3,11):
 for n in range(L):
  for w in product((0,1),repeat=n):assert gate(w,L)==0
 w=tuple(j%2 for j in range(L))
 assert gate(w,L)==a**L
 assert gate(tuple(sorted(w)),L)==0
for q in (F(1,10),F(1,2),F(9,10)):assert q-1<0
print("hidden-chain orders 3–10, exact alternating release and reordered null")
print("PASS")
