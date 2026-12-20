from fractions import Fraction as F
from math import prod
def multiply(p,x):
 q=[F(0)]*(len(p)+1)
 for j,t in enumerate(p):
  q[j]+=t*x/(1+x);q[j+1]+=t/(1+x)
 return q
for n in (1,2,3):
 for k in range(1,2*n+3):
  p=(k-1)//2; a=[F(1)+F(i+1,2*n+k+3) for i in range(2*n+k+2)]
  h=F(1,10)
  # Large-only schedule guarantees exact-branch hypotheses for p>0.
  w=[h*(j+1) for j in range(n)]; P=[F(1)]
  for x in w:P=multiply(P,x*x)
  j=max(range(min(p,n)+1),key=lambda j:P[j]);shift=k-1-2*j
  N=lambda s:s**shift*prod((s*s+x*x)/(1+x*x) for x in w)
  residues=[N(-r)/prod(z-r for z in a if z!=r) for r in a]
  assert sum(residues)==0
  assert abs(sum(t/r**k for r,t in zip(a,residues)))>=P[j]/prod(a)>0
  for x in w:
   assert sum(t*r/(r*r+x*x) for r,t in zip(a,residues))==0
   assert sum(t/(r*r+x*x) for r,t in zip(a,residues))==0
  if p<n:
   hi=[F(1,3)]*(n-p);PH=lambda s:prod((s*s+x*x)/(1+x*x) for x in hi)
   target=h**(2*(n-p))
   N2=lambda s:target*s**(k-1)*PH(s)/PH(0)
   z=[N2(-r)/prod(x-r for x in a if x!=r) for r in a]
   assert sum(z)==0 and abs(sum(t/r**k for r,t in zip(a,z)))==target/prod(a)
  else: assert P[j]>=F(1,n+1)
 print('queries',n,'verified both parities through order',2*n+2)
print('PASS')
