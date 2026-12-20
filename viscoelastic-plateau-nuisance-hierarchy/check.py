from fractions import Fraction as F
from math import prod
for n in range(1,5):
 k=2*n; N=2*n+k+2
 r=[F(1)+F(i+1,N+1) for i in range(N)]
 w=[F(i+1,n+2) for i in range(n)]
 P=lambda s:prod((s*s+x*x)/(1+x*x) for x in w)
 pl=prod(1/(1+x*x) for x in w)
 D=lambda s:prod(s+x for x in r)
 B=P(0)/(pl*D(0))
 raw=P(0)/D(0)
 assert B*pl==raw
 resid=[P(-x)*(1+B*(-x)**(N-2*n))/prod(y-x for y in r if y!=x) for x in r]
 mass=[-d/x for d,x in zip(resid,r)]
 assert sum(mass)==0
 assert sum(z/x**k for z,x in zip(mass,r))!=0
 for x in w:
  real=raw+sum(z*x*x/(x*x+y*y) for y,z in zip(r,mass))
  imag=sum(z*x*y/(x*x+y*y) for y,z in zip(r,mass))
  assert real==imag==0
 print('complex queries',n,'even moment',k,'exact alias even with total increment fixed')
print('PASS')
