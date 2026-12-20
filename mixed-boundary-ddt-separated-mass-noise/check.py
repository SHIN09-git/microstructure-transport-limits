from fractions import Fraction as Q
from math import comb, factorial
def mul(a,b):
 c=[Q(0)]*(len(a)+len(b)-1)
 for i,u in enumerate(a):
  for j,v in enumerate(b):
   c[i+j]+=u*v
 return c
def pow_(a,n):
 y=[Q(1)]
 for i in range(n):y=mul(y,a)
 return y
checks=0
for n in range(2,10,2):
 d=Q(1,13); R=6*d
 x=[-d+2*d*j/n for j in range(n+1)]
 for j in range(n+1):
  den=Q(1)
  for m in range(n+1):
   if m!=j:den*=abs(x[j]-x[m])
  assert den==(2*d/n)**n*factorial(j)*factorial(n-j)
  checks+=1
 assert (2*d/(R-d))**(n+1)<1
print("Exact Lagrange denominators and contour contraction:",checks)
a,b,K=Q(1),Q(5,2),Q(18)
x=[-a/(4*b-a),Q(1)/(4*b-a)]
ox=[1-x[0],-x[1]]
h=(K+a)/(4*b-a)
for n in range(1,12):
 P=[Q(0)]*(n+1)
 for j in range((n+1)//2,n+1):
  for k,v in enumerate(mul(pow_(x,j),pow_(ox,n-j))):
   P[k]+=comb(n,j)*v
 assert sum(abs(v)*K**k for k,v in enumerate(P))<=(1+2*h)**n
print("Weighted Bernstein coefficient norm: PASS")
for a,h in ((Q(1),Q(1,19)),(Q(2),Q(1,97))):
 assert a+h<a+2*h<4*a-2*h<4*a-h<4*a
 assert 4*a+4*h<4*a+8*h
print("Touching-threshold packet geometry: PASS")
