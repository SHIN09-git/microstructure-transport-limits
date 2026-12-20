from fractions import Fraction as F
from math import factorial
from itertools import product
def lag(nodes,v,l):
 p=F(1)
 for j,u in enumerate(nodes):
  if l!=j:p*=(v-u)/(nodes[l]-u)
 return p
for n in range(2,9):
 for p in (2,3,5,8):
  for j in range(n+1):
   xs=[F(j*p+i,(n+1)*p) for i in range(p+1)]
   for k in range(n+1):
    v=F(k,n); L=[lag(xs,v,l) for l in range(p+1)]
    assert sum(L)==1 and sum(abs(a) for a in L)<=F(((n+1)*p)**p*2**p,factorial(p))
    assert sum(z*x**p for z,x in zip(L,xs))==v**p
def roots(xs):
 a=[F(1)]
 for x in xs:
  r=[F(0)]*(len(a)+1)
  for j,b in enumerate(a):r[j]-=x*b;r[j+1]+=b
  a=r
 return a
def value(a,x):return sum(v*x**j for j,v in enumerate(a))
s=[F(1),F(7,9),F(1,2)];t=[F(1),F(3,8),F(4,11)]
a=roots(s);b=roots(t)
assert sum(a)==sum(b)==0
for x,y in list(product(s,[F(2,3),F(1,3)]))+list(product([F(2,3),F(1,3)],t)):
 assert value(a,x)*value(b,y)==0
assert value(a,F(3,4))*value(b,F(8,9))!=0
print("exact staircase extrapolation and three-by-three invisible dwell-line certificate")
print("PASS")
