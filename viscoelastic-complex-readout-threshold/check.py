from fractions import Fraction as F
from math import prod
n=3
r=tuple(map(F,range(1,2*n+1)))
for shared in (True,False):
 w=tuple(map(F,range(1,n if shared else n+1)))
 num=lambda s:(s if shared else 1)*prod(s*s+v*v for v in w)
 den=lambda s:prod(s+v for v in r)
 d=[-num(-a)/(a*prod(b-a for b in r if b!=a)) for a in r]
 c=num(F(0))/den(F(0))
 assert len([v for v in d if v>0])==len([v for v in d if v<0])==n
 assert (sum(d)==0)==shared
 for t in map(F,(0,1,2,7,23)):
  assert c+sum(z*t/(t+a) for a,z in zip(r,d))==num(t)/den(t)
 print('shared endpoints' if shared else 'unknown endpoints', '; modes each',n,'; common frequencies',len(w))
 print('baseline difference',c,'; signed high-plateau difference',c+sum(d))
print('PASS')
