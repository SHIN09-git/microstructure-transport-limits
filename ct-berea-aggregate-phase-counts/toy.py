from itertools import product
from fractions import Fraction as F
from random import Random
rng=Random(213)
cases=0
for n in range(1,10):
    for _ in range(20):
        a=[F(rng.randrange(20),100) for k in range(n)]
        b=[F(rng.randrange(20),100) for k in range(n)]
        h=rng.randrange(n+1)
        tau=rng.randrange(5)
        q0=max(0,h-tau);q1=min(n,h+tau)
        z=[s for s in product((0,1),repeat=n) if q0<=sum(s)<=q1]
        assert min(sum(x for x,y in zip(a,s) if not y) for s in z)==sum(sorted(a)[:n-q1])
        assert min(sum(x for x,y in zip(b,s) if y) for s in z)==sum(sorted(b)[:q0])
        for q in range(n+1):
            X=sum(sorted(a)[:q]);Y=sum(sorted(a,reverse=True)[:q])
            assert Y-X<=min(q,n-q)*(max(a)-min(a))
        cases+=1
print('exact aggregate endpoint and range-penalty cases',cases)
print('PASS')
