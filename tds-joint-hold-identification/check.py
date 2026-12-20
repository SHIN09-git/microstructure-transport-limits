from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import comb
beta=[F(3,2),F(7,5),F(1),F(11,10)]
a=[F(1,256)*3**j for j in range(4)]
even=[];odd=[]
for bits in product((0,1),repeat=4):
 E=F(1)+sum(u*v for u,v in zip(a,bits))
 X=F(2)+sum(u*b*v for u,b,v in zip(a,beta,bits))
 (odd if sum(bits)%2 else even).append((E,X))
assert len({E for E,X in even+odd})==16
assert {E for E,X in even}.isdisjoint({E for E,X in odd})
for b in beta:
 assert Counter(X-b*E for E,X in even)==Counter(X-b*E for E,X in odd)
def moments(n,kmax):
 p=[F(k==0) for k in range(kmax+1)]
 for _ in range(n):
  p=[sum(comb(k,j)*p[k-j]*F(1,j+1) for j in range(k+1)) for k in range(kmax+1)]
 return p
for n in range(1,8):
 m=moments(n,16)
 assert m[1]==F(n,2) and m[2]==F(n,3)+F(n*(n-1),4)
 assert min(m)>0
print("four exact projected multisets; positive triangular moment coefficients in seven ramp orders")
print("PASS")
