from fractions import Fraction as F
from itertools import product
def v(a,b):return F(a),F(b)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def det(a,b):return a[0]*b[1]-a[1]*b[0]
t=v(F(2,5),F(5,3));q=v(F(-3,4),F(1,2))
assert det(t,q)
w=(-q[1],q[0])
for p,r,k in [(F(2),F(1,3),F(7,5)),(F(5,4),F(-1,2),F(9,4)),(F(3,2),F(3,7),F(1))]:
 D=p*k-r*r
 assert D>0
 n=mul(1/k,add(q,mul(-r,t)))
 H=[[p*t[i]*t[j]+r*(t[i]*n[j]+n[i]*t[j])+k*n[i]*n[j] for j in range(2)] for i in range(2)]
 assert H==[[D/k*t[i]*t[j]+q[i]*q[j]/k for j in range(2)] for i in range(2)]
 Hw=[dot(x,w) for x in H]
 # (normalization factor for A_0 is sqrt(D), which cancels here)
 assert k*dot(w,Hw)/(dot(w,t)**2)==D
 print('exact physical contact-normal trace identity verified at det(A) =',D)
print('Only algebraic transmission arithmetic, not a simulated material image.')
