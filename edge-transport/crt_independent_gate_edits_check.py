from itertools import product
from fractions import Fraction as Q
from math import prod

for q,p in ((7,17),(11,19)):
    for sign in range(q):
        assert sum(pr<q and pr==sign for pr in range(p))==1
    for priv_shift in range(p):
        # For any signal shift, active private slots still traverse every sign.
        assert sorted((pr+priv_shift)%p for pr in range(p)
                      if (pr+priv_shift)%p<q)==list(range(q))
    survivors=[(t1,t2,t3,t4) for t1,t2,t3,t4 in product(range(q),repeat=4)
               if all((t+t4)%q==0 for t in (t1,t2,t3))]
    assert len(survivors)==q and all(all(x!=0 for x in t) for t in survivors if t[3])
    for a,b in product(range(q),repeat=2):
        if a!=b:
            private=0
            free_sum=(-a)%q
            assert ((free_sum+a)%q==private) and ((free_sum+b)%q!=private)
    print('module moduli',q,p,'marginal',Q(1,p),'nonconstant survivors',q-1)
for mods in ((2,3,5,7,11),(2,7,11,17,19)):
    states={tuple(i % m for m in mods) for i in range(prod(mods))}
    assert len(states)==prod(mods)
    print('CRT cardinality',mods,len(states))
