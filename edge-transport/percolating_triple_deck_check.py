"""Exact cyclic matching and scaling; smooth cut/transport in the proof."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
N=24
A=(2,4,12,13,15,17,18,19,20,21,22,23)
B=(1,6,12,14,15,16,17,19,20,21,22,23)
def deck(X,order):
    return Counter(tuple((y-x)%N for y in rest)
                   for x in X for rest in product(X,repeat=order-1))
assert len(A)==len(B) and deck(A,3)==deck(B,3)
assert deck(A,4)[(2,10,13)]==2 and deck(B,4)[(2,10,13)]==1
print("three-deck cumulative multiplicity",sum(deck(A,3).values()))
print("fourth witness counts",deck(A,4)[(2,10,13)],deck(B,4)[(2,10,13)])
for m in (5,8,12):
    h=F(1,2**m)
    t=h*h/10
    mu=t*h
    assert mu**4==h**12/10000
    print(h,mu,"finite-contrast fourth core scale",mu**4)
