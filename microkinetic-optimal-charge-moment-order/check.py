from fractions import Fraction as F
from math import comb,factorial,prod
for n in [2,3,4,6]:
    g=[(-1)**(n-1-i)*comb(n-1,i) for i in range(n)]
    assert all(sum(x*i**j for i,x in enumerate(g))==0 for j in range(n-1))
    assert sum(x*i**(n-1) for i,x in enumerate(g))==factorial(n-1)
    Z=list(range(2*n))
    w=[F(1,prod(a-b for b in Z if b!=a)) for a in Z]
    assert len([a for a in w if a>0])==n
    assert all(sum(x*a**j for a,x in zip(Z,w))==0 for j in range(2*n-1))
    assert sum(x*a**(2*n-1) for a,x in zip(Z,w))==1
    print(n,"known-level first visible order",2*n-2,"unknown-level threshold",2*n-1)
print("exact moment cancellations and distinct stationary support verified")
