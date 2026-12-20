from fractions import Fraction as F
from itertools import product
def prob(tree, a, t, m):
    i=1
    while i<len(tree):
        b=a[(tree[i]+t)%m]; i=2*i+b
    return i
A=(1,1,1,0,0,1,0); B=(1,1,0,0,0,1,0)
for q in (1,2):
    m=len(A); max_disc=F(0)
    for loc in product(range(m),repeat=(2**q-1)):
        tree=(-1,)+loc
        a=[prob(tree,A,t,m) for t in range(m)]
        b=[prob(tree,B,t,m) for t in range(m)]
        c=sum(x!=y for x,y in zip(a,b))
        tv=F(sum(abs(a.count(j)-b.count(j)) for j in set(a+b)),2*m)
        assert tv<=F(c,m)<=F(2**q-1,m)
        max_disc=max(max_disc,F(c,m))
    print('depth',q,'union upper',F(2**q-1,m),'max coupled disagreement',max_disc)
def post(t, p):
    ones=t.count(1); zeros=len(t)-ones
    a=(1-p)**ones*p**zeros
    b=p**ones*(1-p)**zeros
    return a/(a+b)
# Adaptive second address. Compare factorized posterior to direct Bayes.
for t in product((0,1),repeat=3):
    by=(0,0 if t[0] else 1,1)
    p=F(3,8); w={}
    for bits in product((0,1),repeat=2):
        a=F(1)
        for j,y in zip(by,t):
            a*=1-p if bits[j]==y else p
        w[bits]=a
    z=sum(w.values())
    for bits,a in w.items():
        prod=F(1)
        for i,x in enumerate(bits):
            p_i=post(tuple(t[k] for k,j in enumerate(by) if j==i),p)
            prod*=p_i if x else (1-p_i)
        assert a/z==prod
print('fresh BSC adaptive posterior factorization: exact rational PASS')
for s in (2,3,4,5):
    r=F(1,2**s); h=r*r; eps=r**3; g=F(1,4)
    assert h*h/(eps*eps*g*g)==1/(h*g*g)
print('noisy correction budget agrees with information exponent on four dyadic levels')
