from itertools import combinations
from fractions import Fraction as F
n=4
blocks={(0,)*n}
for i in range(n):
    for L in range(1,n):
        S={(i+j)%n for j in range(L)}
        blocks.add(tuple(int(k in S) for k in range(n)))
assert len(blocks)==1+n*(n-1)
W={(k,)*n for k in range(5)}
L={tuple(t+s for t,s in zip(v,w)) for v in blocks for w in W}
Z=(0,)*n
Q=L-{Z}
sums={tuple(a+b for a,b in zip(v,w)) for v in Q for w in Q}
G=Q-sums
assert G=={tuple(int(i==j) for i in range(n)) for j in range(n)}
B=(1,)*n
assert B not in blocks and B in L
p={v:F(i+1,7) for i,v in enumerate(sorted(blocks))}
q=F(13,11)
C={tuple(t+k for t in v):w*q**k for k in range(5) for v,w in p.items()}
assert C[B]/C[Z]==q
for v in L:
    prior=tuple(i-1 for i in v)
    assert C[v]-q*C.get(prior,0)==p.get(v,0)
print("proper block count",len(blocks),"indecomposable labels",len(G),"product ratio",q)
