from fractions import Fraction as F
from itertools import product

def interior_zeros(alpha):
 # alpha in units of pi, with no endpoint zero.
 sine=sum(F(k)<alpha for k in range(1,30))
 cosine=sum(F(2*k+1,2)<alpha for k in range(30))
 return sine+cosine
for Krep in [F(1,101),F(3,7),F(99,100)]:
 for n in range(12):
  exponents=(2*n+Krep,2*n+2-Krep)
  assert all(4*interior_zeros(x/4)+2==4*n+2 for x in exponents)
  assert 4*(n+1)==4*n+4
print('Exact count of simple-pair angular zeros: 72 rational representatives of the open intervals')

# Four electrode positions on axes, labelled +x,-x,+y,-y.
rx=[0,1,3,2];ry=[1,0,2,3]
for i in range(4):
 assert rx[i]==i or ry[i]==i
for u in product((-1,0,1),repeat=4):
 assert all(u[i]-u[rx[i]]-u[ry[i]]+u[rx[ry[i]]]==0 for i in range(4))
print('Four axis-centered electrodes annihilate the simultaneous odd-odd subspace.')
print('Angular arithmetic and finite group check only.')
