from fractions import Fraction as F
from itertools import product
L=8
sites=list(product(range(L),repeat=3))
A={p for p in sites if 0 in p}
A.update([p for p in sites if p not in A][:87])
B=set(sites)-A
# Toy motif in each discrete macrocell, with two-pixel face collars.
n=8; active={a for a in range(2,6)}; C=tuple(range(3,5))
# Check a complete random one-dimensional window with the same repeated base and balanced A,B columns.
a={0,1,3,6};b=set(range(L))-a
def codes(S):
    hist={}
    for x in range(L*n):
        v=tuple(2 if p%n in C else 1 if p%n in active and p//n in S else 0
                for j in range(4) for p in ((x+j)%(L*n),))
        hist[v]=hist.get(v,0)+1
    return hist
assert codes(a)==codes(b)
print('entire finite local window distribution agrees in the separated-motif toy')
for n in (2,4,8,16):
    eps=F(1,n**3);delta=F(1,n*n)
    assert delta**3==eps**2 and delta/eps==n
    print('fine pitch',eps,'collar',delta,'window-to-grain-order',n)
