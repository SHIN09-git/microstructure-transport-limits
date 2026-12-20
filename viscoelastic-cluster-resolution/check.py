from fractions import Fraction as F
from math import comb
def add(z,w):return (z[0]+w[0],z[1]+w[1])
for n in (1,2,3,4):
 m=2*n-1; h=F(1,32); r=[1+k*h for k in range(m+1)]
 w=[F((-1)**k*comb(m,k),2**(m-1)) for k in range(m+1)]
 assert sum(v for v in w if v>0)==1 and sum(w)==0
 assert sum(abs(sum(w[:k+1]))*h for k in range(m))==h
 assert all(sum(c*t**j for c,t in zip(w,r))==0 for j in range(m))
 assert sum(c*t**m for c,t in zip(w,r))!=0
 for omega in map(F,(1,2,5)):
  z=(sum(c*omega**2/(omega**2+t*t) for c,t in zip(w,r)),
     sum(c*omega*t/(omega**2+t*t) for c,t in zip(w,r)))
  bound=F(1)
  for k in range(1,m+1):bound*=k*h
  bound/=2**(m-1)
  assert 0<sum(v*v for v in z)<=bound**2
 print('modes',n,'matched moments',m-1,'W1',h,'response exponent',m)
print('PASS')
