from fractions import Fraction as F
from math import prod
# All measurement y and pole a lists are reciprocal invariant.
ys=[F(1,4),F(1),F(4)]
rs=[F(1,3),F(1,2),F(2),F(3)]
a=[v*v for v in rs]
P=lambda y:prod(y-k for k in ys)
res=[P(-k)/prod(q-k for q in a if q!=k) for k in a]
inc=[c/r for c,r in zip(res,rs)]
assert sum(v>0 for v in inc)==sum(v<0 for v in inc)==2
assert sum(inc)==0
assert all(sum(c/(q+k) for c,k in zip(res,a))==0 for q in ys)
assert sum(c/(3+k) for c,k in zip(res,a))!=0
print('loss: two modes each; three aliased squared frequencies',*ys)
print('equal increments:',sum(v for v in inc if v>0))
for low,high in [(True,True),(True,False),(False,True),(False,False)]:
 n=2; z=list(map(F,range(1,2*n+1-int(low)-int(high))))
 P=lambda y:(y if low else 1)*prod(y-v for v in z)
 Q=lambda y:prod(y+k for k in a)
 C=P(F(0))/Q(F(0))
 ds=[-P(-k)/(k*prod(q-k for q in a if q!=k)) for k in a]
 assert sum(v>0 for v in ds)==sum(v<0 for v in ds)==n
 assert (C==0)==low and ((C+sum(ds))==0)==high
 assert all(C+sum(v*q/(q+k) for v,k in zip(ds,a))==0 for q in z)
 print('storage low/high known:',low,high,'aliased samples:',len(z))
print('PASS')
