from fractions import Fraction as F
from itertools import combinations, product
from random import Random

def float_free_tangent(a, b, r, q):
    return sum(min(x,q*q*y/(r*r)) for x,y in zip(a,b))-(q-1)**2/r

def eval_adversarial(a,b,r):
    def f(bits):
        loss=sum(x for x,t in zip(a,bits) if not t)
        saved=sum(x for x,t in zip(b,bits) if t)
        return loss+1/(r-saved)-1/r
    # Try every canonical threshold, then audit against all 2^n outcomes.
    chosen=sorted(range(len(a)),key=lambda i:(not b[i],a[i]/b[i] if b[i] else a[i]),reverse=True)
    prefix=min(f([i in chosen[:j] for i in range(len(a))]) for j in range(len(a)+1))
    real=min(f(z) for z in product((0,1),repeat=len(a)))
    return real,prefix

r=F(1); a=[F(2,5)]*2; b=[F(1,5)]*2
assert float_free_tangent(a,b,r,F(1))==F(2,5)
assert float_free_tangent(a,b,r,F(3,2))==F(11,20)
assert eval_adversarial(a,b,r)==(F(13,20),F(13,20))
print('toy: linear 2/5; rational tangent 11/20; exact binary worst-case 13/20')

rng=Random(12512)
ncase=0
for n in range(3,9):
    for _ in range(10):
        ra=[F(rng.randrange(10),100) for _ in range(n)]
        rb=[F(rng.randrange(10),100) for _ in range(n)]
        k=n-2
        ss=list(combinations(range(n),k))
        for h in range(6):
            q=F(20+h,20)
            top=sorted(range(n),key=lambda i:(min(ra[i],q*q*rb[i]),i),reverse=True)[:k]
            def t(S):
                return float_free_tangent([ra[i] for i in S],[rb[i] for i in S],r,q)
            assert t(top)==max(map(t,ss))
            lo,up=eval_adversarial([ra[i] for i in top],[rb[i] for i in top],r)
            assert t(top)<=lo<=up
            ncase+=1
print('exact small randomized subset certificates',ncase)
print('PASS')
