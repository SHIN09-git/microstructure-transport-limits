from fractions import Fraction as F
from math import comb

# Max-envelope proposal has both claimed accepted weight marginals.
A=list(map(F,['1/2','1/3','1/6','0']));B=list(map(F,['1/6','1/2','0','1/3']))
M=sum(max(a,b) for a,b in zip(A,B))
for W in (A,B):
    accepted=[max(a,b)/M*w/max(a,b) for a,b,w in zip(A,B,W)]
    assert sum(accepted)==1/M
    assert [p*M for p in accepted]==W
assert M==F(3,2)
print('envelope toy M',M)

def tail(n,x,p):
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(x,n+1))
cases=0
for n in range(1,12):
    lower=[F(0)]+[max(F(j,24) for j in range(24) if tail(n,x,F(j,24))<=F(1,40)) for x in range(1,n+1)]
    assert lower==sorted(lower)
    for j in range(43):
        p=F(j,42)
        fail=sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(n+1) if lower[i]>p)
        assert fail<=F(1,40)
        cases+=1
print('exact binomial toy coverage checks',cases)
print('PASS')
