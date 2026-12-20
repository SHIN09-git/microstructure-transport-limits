from fractions import Fraction as Q
from math import comb
k=12; a=Q(1,4); b=Q(3,4); dx=(b-a)/k
x=[a+i*dx for i in range(k+1)]
c=[Q((-1)**i*comb(k,i),2**k) for i in range(k+1)]
assert sum(map(abs,c))==1
assert all(sum(z*t**j for z,t in zip(c,x))==0 for j in range(k))
m=[z*t*t*(1-t*t) for z,t in zip(c,x)]
assert all(sum(z*t**j for z,t in zip(m,x))==0 for j in range(k-4))
f=[(-1)**i*dx/2 for i in range(k+1)]
assert sum(z*t for z,t in zip(m,f))==dx/2*sum(map(abs,m))>0
print("degree < k and weighted degree < k-4 cancellation: PASS")
print("bounded-Lipschitz sawtooth separation: PASS")
