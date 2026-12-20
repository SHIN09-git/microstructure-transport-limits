from fractions import Fraction as F
from math import prod
for n in range(1,5):
 a=[F(1)+F(i+1,2*n+3) for i in range(2*n+2)]
 w=[F(i+1,3) for i in range(n)]
 P=lambda q:prod((q+x*x)/(1+x*x) for x in w)
 D=lambda s:prod(s+r for r in a)
 residues=[P(r*r)/prod(x-r for x in a if x!=r) for r in a]
 assert sum(residues)==0
 assert sum(d/r for d,r in zip(residues,a))==P(F(0))/D(F(0))>0
 for x in w:
  assert sum(d*r/(r*r+x*x) for d,r in zip(residues,a))==0
  assert sum(d/(r*r+x*x) for d,r in zip(residues,a))==0
 print('exact real/imag aliases at',n,'frequencies; viscosity gap nonzero')
print('PASS')
