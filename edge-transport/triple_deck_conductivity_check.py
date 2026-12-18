"""Exact cyclic decks and certified rational bounds on kernel-chain sign."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from math import factorial

n=24
A=(2,4,12,13,15,17,18,19,20,21,22,23)
B=(1,6,12,14,15,16,17,19,20,21,22,23)
def deck(X,k):
    return Counter(tuple((a-x)%n for a in aa)
                   for x in X for aa in __import__('itertools').product(X,repeat=k-1))
assert deck(A,2)==deck(B,2) and deck(A,3)==deck(B,3)
assert all(sum(a in X for a in (i,i+12))==1 for i in range(12) for X in (A,B))
print("exact order-three deck",sum(deck(A,3).values()),"nonzero offsets",len(deck(A,3)))
D4A,D4B=deck(A,4),deck(B,4)
witness=next(k for k,v in D4A.items() if D4B[k]!=v)
assert D4A[witness]!=D4B[witness]
print("order-four witness",witness,D4A[witness],D4B[witness])
PL,PU=F(3141592653589793238,10**18),F(3141592653589793239,10**18)
# Machin identity, with exact alternating arctangent bounds (even lower, odd upper).
def arctan_series(x,m):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(m))
x,y=F(1,5),F(1,239)
assert PL<16*arctan_series(x,24)-4*arctan_series(y,25)
assert 16*arctan_series(x,25)-4*arctan_series(y,24)<PU
# Bound sin on [0,pi/2] by monotonicity and alternating Taylor tails.
def sin_series(x,m):
    return sum((-1)**j * x**(2*j+1)/factorial(2*j+1) for j in range(m))
D=10**8
bounds={12:(D,D)}  # sin(pi/2)=1 exactly
for i in range(1,12):
    l=sin_series(PL*i/24,16)
    u=sin_series(PU*i/24,17)
    assert 0<l<u
    lo,hi=1/(u*u),1/(l*l)
    lo=(lo*D).__floor__()
    hi=(hi*D).__ceil__()
    bounds[i]=lo,hi
def chain(X,side):
    arr={i:v[side] for i,v in bounds.items()}
    def val(a,b):
        k=(a-b)%n
        return arr[min(k,n-k)]
    return F(sum(val(a,b)*val(b,c)*val(c,d) for a,b,c,d in permutations(X,4)),D**3)
LA,UA=chain(A,0),chain(A,1)
LB,UB=chain(B,0),chain(B,1)
assert 10596628<LA<=UA<10596629
assert 9636362<LB<=UB<9636363
q=F(1,530)
assert sum((2*PL)**i/factorial(i) for i in range(21))>530
eps=8*q/(1-q)**3
gap=(1-eps)**3*LA-(1+eps)**3*UB
assert gap>39000
print("rigorous chain enclosing integer intervals",int(LA),int(UA)+1,int(LB),int(UB)+1)
print("positive perturbed-kernel chain gap exceeds 39000")
