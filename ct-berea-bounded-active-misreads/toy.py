from fractions import Fraction as F
from itertools import combinations, product
from random import Random
def small(a,b,r,z):
    s=sum(x for x,bit in zip(b,z) if bit)
    return sum(x for x,bit in zip(a,z) if not bit)+1/(r-s)-1/r
def robust(a,b,r,z,e):
    x=sorted((a[i] for i,v in enumerate(z) if not v),reverse=True)
    y=sorted((b[i] for i,v in enumerate(z) if v),reverse=True)
    return sum(x[e:])+1/(r-sum(y[e:]))-1/r
r=F(1);rg=Random(772)
count=0
for k in range(1,8):
    bits=list(product((0,1),repeat=k))
    for _ in range(20):
        a=[F(rg.randrange(12),100) for _ in range(k)]
        b=[F(rg.randrange(12),100) for _ in range(k)]
        for e in range(k+1):
            retain=max(0,k-2*e)
            exact=min(robust(a,b,r,z,e) for z in bits)
            residual=min(small([a[i] for i in s],[b[i] for i in s],r,z)
                for s in combinations(range(k),retain)
                for z in product((0,1),repeat=retain))
            assert exact==residual
            c=F(23,20);la=c*c
            score=sorted(min(x,la*y) for x,y in zip(a,b))
            assert sum(score[:retain])-(c-1)**2<=exact
            count+=1
print('exact worst-report / two-trim identity cases',count)
print('PASS')
