from fractions import Fraction as F
from math import exp,sqrt,erf
from itertools import product

edges=[F(-3),F(-2),F(-5,4),F(-1,4)]
for x,y,z in product([F(-11,4),F(-5,2)], [F(-7,4),F(-3,2)], [F(-1),F(-3,4)]):
 assert edges[0]<x<edges[1]<y<edges[2]<z<edges[3]
 assert x+y<edges[1]+edges[2]<y+z
print('Exact separation of adjacent interval-pair moment slopes on rational sample triples.')
lam=F(3,7);tau=F(2,5);mu=2*lam*tau
pts=[float(x) for x in edges]
def I(l,m,a,b):
 r=sqrt(float(l));shift=float(m)/(2*float(l))
 return (erf(r*(b-shift))-erf(r*(a-shift)))/r
g=[I(lam,mu,a,b) for a,b in zip(pts,pts[1:])]
assert all(v>0 for v in g)
for q,d in [(F(5,7),F(2,9)),(F(3,2),F(-1,8))]:
 h=[I(q,d,a,b) for a,b in zip(pts,pts[1:])]
 r=[g[i]/h[i] for i in range(len(g))]
 assert max(r)-min(r)>1e-3
print('Distinct offset/diffusion examples do not reproduce the same three interval ratios.')
print('The three-root uniqueness proof and conditioning estimates are analytic.')
