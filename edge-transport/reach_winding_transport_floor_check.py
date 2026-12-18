#!/usr/bin/env python3
from fractions import Fraction as F
from math import ceil,prod
from itertools import product

# Use sqrt(3)<7/4 to check margin without floating error.
for r in [F(1,8),F(1,257),F(1,10**6),F(7,12345)]:
    N=ceil(16/r);h=F(1,N)
    assert r/17<=h<=r/16 and r/2-F(21,8)*h>h
    assert 1+F(7,4)<3 and N>=128
    assert ((2*3+1)**3)*F(9,4)==F(3087,4)
conservative_constant=F(12,3087*17**4)
print('integer-count floor factor (using π>3):',conservative_constant,float(conservative_constant))

N=17
zero=(0,0,0)
word = [(1,0,0)]*N + [(0,1,0)]*N + [(-1,0,0)]*N + [(1,1,0)]*N
def displaced(v,d):
    return tuple((a+b)%N for a,b in zip(v,d))
path=[zero]; edges=[]; loops=[]
for d in word:
    endpoint=displaced(path[-1],d)
    if endpoint in path:
        i=path.index(endpoint)
        cycle=edges[i:]+[d]; nodes=path[i:]
        assert len(nodes)==len(set(nodes))==len(cycle)
        wind=tuple(sum(a[k] for a in cycle)//N for k in range(3))
        assert all(sum(a[k] for a in cycle)==N*wind[k] for k in range(3))
        loops.append(wind); path=path[:i+1]; edges=edges[:i]
    else:
        path.append(endpoint); edges.append(d)
assert path==[zero] and not edges
assert tuple(sum(b[k] for b in loops) for k in range(3))==(1,2,0)
assert any(b[0] for b in loops)
print('canceling original closed walk decomposes into simple windings',loops,
      'retained coordinate winding',next(b for b in loops if b[0]))
