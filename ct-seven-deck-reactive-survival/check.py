"""Exact finite geometry for the seven-word survival separator."""
from itertools import product
from fractions import Fraction as F
P=list(product(range(30),range(6),range(6)))
def val(c,i,j,k):
    return (((-1)**i,i%3),((-1)**j,j%3),((-1)**k,k%3),((-1)**(i+j+k+c),i%5))
def slots(c,i,j,k):
    return sum(((p==0)<<2*r) | (((p==0 and s==1) or (p==1 and s==-1))<<(2*r+1)) for r,(s,p) in enumerate(val(c,i,j,k)))
out=[[z for z in P if slots(c,*z)==255] for c in (0,1)]
assert out==[[(0,0,0)],[]]
n=[sum(slots(c,*z).bit_count() for z in P) for c in (0,1)]
assert n[0]==n[1]
# All free sign/private tuples occur equally often by CRT.
from collections import Counter
cc=Counter(((-1)**i,(-1)**j,(-1)**k,i%3,j%3,k%3,i%5) for i,j,k in P)
assert len(cc)==1080 and set(cc.values())=={1}
M=100
delta=F(1,6*M);eps=delta/10
L=7*delta-2*eps
G=min(F(1,30),F(1,6)-7*delta)-2*eps
assert (L,G)==(F(17,1500),F(33,1000)) and G>L>0
print("whole eight-slot witness: A one cell at (0,0,0), B none")
print("same",n[0],"varied balls; 1080 equiprobable free sign/private tuples")
print("exact witness distance 17/1500; all multi-cell tours at least 33/1000")
