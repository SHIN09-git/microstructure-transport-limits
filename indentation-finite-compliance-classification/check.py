from fractions import Fraction as F
from itertools import combinations
from math import prod
p=(F(1),F(4));z=(F(3,2),F(6));ninf=F(1);ainf=F(4,5)
N=lambda s:ninf*prod(s+x for x in z)/prod(s+x for x in p)
w={a:ninf*prod(x-a for x in z)/prod(y-a for y in p if y!=a) for a in p}
sol=[]
for m in range(3):
 for P in combinations(p,m):
  for Z in combinations(z,m):
   if any(not P[i]<Z[i] or (i+1<m and not Z[i]<P[i+1]) for i in range(m)):continue
   if prod(Z)/F(prod(P))!=F(3,2):continue
   R={a:ainf*prod(x-a for x in Z)/prod(y-a for y in P if y!=a) for a in P}
   if any(not 0<t<=w[a] for a,t in R.items()):continue
   if any(sum(v/(a-b)**2 for a,v in w.items())>4*sum(v/(a-b)**2 for a,v in R.items()) for b in Z):continue
   A0=ainf+sum(v/a for a,v in R.items())
   assert 1/(N(0)-A0)-1/(3*A0)==F(85,126)
   assert 1/(ninf-ainf)-1/(3*ainf)==F(55,12)
   sol.append((P,Z))
assert sol==[((F(1),),(F(3,2),)),((F(4),),(F(6),))]
print('known shear plateau ratio 3/2; exactly two passive assignments')
for P,Z in sol: print('poles:',*P,'zeros:',*Z)
print('PASS')
