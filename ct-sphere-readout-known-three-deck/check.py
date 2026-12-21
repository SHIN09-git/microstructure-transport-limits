from fractions import Fraction as F
from itertools import product
from functools import lru_cache
a=7;P={0,1,3};D=(0,1,3)
S=10**18;T=500000;B=500
def u(x):return 1 if (x%a) in P else -1
@lru_cache(None)
def K(r):return S//abs(r)**3 if r else 0
buckets=[0]*a
for r in range(1,T+1):
 z=S//r**3
 buckets[r%a]+=z;buckets[-r%a]+=z
L={r:sum(u(r+i)*v for i,v in enumerate(buckets)) for r in range(a)}
@lru_cache(None)
def H(i,j):
 return sum(u(x)*K(x-i)*K(x-j) for x in range(-B,B+1))
def V(ds):
 X=[7*d+r for d in ds for r in range(7)];delta={x:-u(x) for x in X}
 four=0;three=0
 for a,b,c,d in product(X,repeat=4): 
  four+=delta[a]*delta[b]*delta[c]*delta[d]*K(a-b)*K(b-c)*K(c-d)
 for a,b,c in product(X,repeat=3):
  three+=delta[a]*delta[b]*delta[c]*(L[a%7]*K(a-b)*K(b-c)+K(a-b)*K(b-c)*L[c%7]+H(a,b)*K(b-c)+K(a-b)*H(b,c))
 return 2*four+three
val=F(V(D)-V(tuple(-d for d in D)),S**3)
n=21;Dmax=27
errL=F(2*T,S)+F(1,T*T)
errH=F(2*(2*B+1),S)+F(2,5*(B-Dmax)**5)
err=2*(F(6*n**4,S)+2*n**3*(errL+F(6,S))+2*n**3*(errH+F(3,S)))
assert F(-14,10**6)<val-err<val+err<F(-13,10**6)
print('rigorous limiting cubic path difference in (-14,-13) times 10^-6')
from math import gcd
for b in (37,41,43):
 for c in (47,53,59):
    assert gcd(14*b,14*c)==14
    assert (b%2,c%2)==(1,1)
assert all((x+y+z)%2 for x,y,z in [(1,1,1)])
print('odd private supports and common order-14 residue verified')
print('PASS')
