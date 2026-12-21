from fractions import Fraction as F
from math import comb
from itertools import product
for L in (1,4,8,12):
 nodes=[(i,d-i) for d in range(L+1) for i in range(d+1)]
 for row,(i,j) in enumerate(nodes):
  for col,(a,b) in enumerate(nodes):
   if col>=row:assert comb(i,a)*comb(j,b)==(row==col)
for v in ((F(1),F(-1),F(2),F(-2)),(F(0),F(1,8),F(-3),F(4))):
 p=[F(1) if x>=0 else F(1,2) for x in v]
 q=[F(3,2)-t for t in p]
 pv=sum(t*x for t,x in zip(p,v));qv=sum(t*x for t,x in zip(q,v))
 assert pv-qv==sum(abs(x) for x in v)/2
 assert max(abs(pv),abs(qv))>=sum(abs(x) for x in v)/4
E=32; L=2*E; theta=F(1,2)
H=L+3; R=H+2*L
assert 2*theta/R==F(1,195)
print("PASS polynomial sampling, normalized perimeter rank separation and packing exponent")
