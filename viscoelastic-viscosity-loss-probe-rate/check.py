from fractions import Fraction as F
from math import prod
for n in range(1,5):
 rates=[F(1)+F(i+1,2*n+4) for i in range(2*n+3)]
 h=F(1,8)
 ys=[(h*(i+1))**2 for i in range(n)]
 def interp(r):
  w=[prod(-v/(y-v) for v in ys if v!=y) for y in ys]
  return sum(q*r/(r*r+y) for q,y in zip(w,ys))
 for r in rates: assert 1/r-interp(r)==prod(ys)/(r*prod(r*r+y for y in ys))
 allfreq=[F(1,16)]+[F(i+1,2) for i in range(n-1)]
 high=[q*q for q in allfreq if q>=h]
 P=lambda y:prod((y-v)/(1+v) for v in high)
 D=lambda y:prod(y+r*r for r in rates)
 Dprime=lambda r:prod(x*x-r*r for x in rates if x!=r)
 integ=lambda fun:sum(fun(-r*r)/(r*Dprime(r)) for r in rates)
 A=-integ(P)/integ(lambda y:y*P(y)**2)
 N=lambda q:P(q)*(1+A*q*P(q))
 masses=[N(-r*r)/(r*Dprime(r)) for r in rates]
 assert sum(masses)==0
 assert sum(w/r for r,w in zip(rates,masses))==P(0)/D(0)!=0
 assert all(sum(w*r/(r*r+y) for r,w in zip(rates,masses))==0 for y in high)
 print('probes',n,'positive interpolation gap exact; signed adversary matched',len(high),'high nodes')
print('PASS')
