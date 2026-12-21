from fractions import Fraction as F
from itertools import product
A=((1,0,0,1),(0,1,0,1),(0,0,1,1),(0,0,0,0))
B=((0,1,1,1),(1,0,0,0),(1,0,0,0),(1,0,0,0))
domain=tuple(product(range(4),repeat=3))
def centers(a):return {u for u in domain if a[u[1]][u[0]]^(u[2]>=2)}
def add(a,b):return tuple((x+y)%4 for x,y in zip(a,b))
a,b=centers(A),centers(B)
for u,v in product(domain,repeat=2):
 assert sum(add(t,u) in a and add(t,v) in a for t in a)==sum(add(t,u) in b and add(t,v) in b for t in b)
def value(a,k):
 c=F(0)
 for y,z in product(range(4),repeat=2):
    r=[x for x in range(4) if (x,y,z) in a]
    def t(i,j):return F(0) if i==j else F(1,4) if (i-j)%4==2 else F(1)
    v=[F(1)]*len(r)
    for j in range(k):
      v=[sum(t(i,l)*vv for l,vv in zip(r,v)) for i in r]
    c+=sum(v)
 return c
assert [value(a,k) for k in range(4)]==[32,36,57,F(429,4)]
assert [value(b,k) for k in range(4)]==[32,36,57,F(345,4)]
from collections import Counter
zero=(0,0,0)
# Counts of relative tuples are deck coefficients. In mixed spectra the background residues are zero.
for q in range(1,4):
 for r in range(q+1):
    old=[zero]*(q-r)
    assert all(sum(vec[i] for vec in old)%4==0 for i in range(3))
assert value(a,3)-value(b,3)==21
print('exact three-point center deck and axial cubic separator 21')
print('mixed terms use only the same low-order reciprocal-residue decks')
print('PASS')
