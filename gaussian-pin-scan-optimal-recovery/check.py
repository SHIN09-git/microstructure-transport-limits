from fractions import Fraction as F
from itertools import product
from math import log,sqrt

factors=[(0,F(2,3),F(4,5)),(2,F(3,4),F(1,5)),(0,F(1,4),F(1,2)),(1,F(1,2),F(3,7))]
masses={}
for bits in product((0,1),repeat=3):
    w=F(1,8)
    for i,u,v in factors: w*= (u,v)[bits[i]]
    masses[bits]=w
Z=sum(masses.values())
pp=[[sum(w for b,w in masses.items() if b[i]==j)/Z for j in range(2)] for i in range(3)]
for bits,w in masses.items():
    assert w/Z==pp[0][bits[0]]*pp[1][bits[1]]*pp[2][bits[2]]
print('independent cell likelihood factors give the exact product posterior')

R=[F(1,2),F(4,3),F(6,5),F(2,3)]
d=[F(2,3),F(1,5),F(5,6),F(1,7)]
A=[abs(r-1) for r in R]
D=sum(d[i]*(A[i]-A[i-1]) for i in range(4))
assert D==-sum(A[i]*(d[(i+1)%4]-d[i]) for i in range(4))
print('periodic divided-difference drift identity is exact')
for beta in (.25,.5,1.):
    for n in (10000,10000000):
        q=2*beta+5
        K=(n/log(n))**(1/q)
        delta=sqrt(K*log(n)/n)
        assert abs(log(K**(-beta)/delta**(beta/(beta+2))))<1e-12
        K=n**(1/q)
        assert abs(log(K**(-beta)/(K*K*sqrt(K/n))))<1e-12
print('sup and average observation-budget powers balance')
