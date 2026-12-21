"""Homometric row and exact first derivative of its three-vertex Newton chain."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
U=(0,4,11)
W=(-1,0,1)
def shape(eta):return [u+w+(eta if w==0 else 0) for u in U for w in W]
def d(T):return Counter(x-y for x,y in product(T,repeat=2))
assert len(set(shape(F(1,10))))==9
assert d(shape(F(1,10)))==d(shape(F(-1,10)))
x=[(u+w,int(w==0)) for u in U for w in W]
def K(a,b):
    z=a[0]-b[0]
    return F(1,abs(z)),F(-1 if z>0 else 1,abs(z)**2)*(a[1]-b[1])
D=F(0);Drep=F(0)
for i,j,k in product(range(9),repeat=3):
    if i==j or j==k:continue
    a,b=K(x[i],x[j]);c,d=K(x[j],x[k])
    D+=a*d+b*c
    if i==k:Drep+=a*d+b*c
assert Drep==0
assert D==F(-4187,324000)
print("exact homometric pair: nine distinct centers; ordered differences match")
print("three-vertex Newton coefficient derivative:",D,"with repeated-terminal contribution zero")
print("three shifted middle spheres establish a local volume-preserving calibration ambiguity")
