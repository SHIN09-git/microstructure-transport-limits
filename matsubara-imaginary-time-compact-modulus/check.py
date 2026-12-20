from fractions import Fraction as Q
from math import comb
for n in (4,8,16,32):
    p=[Q(comb(n,j),2**(n-1)) if j%2==0 else Q(0) for j in range(n+1)]
    q=[Q(comb(n,j),2**(n-1)) if j%2 else Q(0) for j in range(n+1)]
    assert sum(p)==sum(q)==1
    assert min(abs(i-j) for i,b in enumerate(p) for j,c in enumerate(q) if b*c)==1
    D=lambda z:sum((u-v)*z**j for j,(u,v) in enumerate(zip(p,q)))
    for z in (Q(1),Q(2,3),Q(1,2)): assert D(z)==(1-z)**n*Q(2)**(1-n)
    print(n,"W1 floor",Q(1,n),"uniform curve ceiling",4*Q(1,2*n)**n)
print("PASS")
