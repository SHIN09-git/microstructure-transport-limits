from fractions import Fraction as F
S=2**256; X=32; N=180; tail=F(1,2**130)
def coeff(rho):
 c=[F(1),1+rho]
 for j in range(1,N+1):c.append(((2*j+1+rho)*c[-1]-c[-2])/(j+1)**2)
 I=[F(1)]
 for j in range(N+1):I.append(I[-1]*F(2*j+2,2*j+3))
 v=[(-1)**j*c[j]*I[j]*X**j for j in range(N+2)]
 assert (1+rho)*X<N+1 and abs(v[-1])<tail
 return [p.numerator*S//p.denominator for p in v[:-1]],[ -((-p.numerator*S)//p.denominator) for p in v[:-1]]
def ev(C,n,d,up=False):
 acc=0
 for a in C[::-1]:acc=a+(-((-acc*n)//d) if up else (acc*n)//d)
 return F(acc,S)+(tail if up else -tail)
rho=F(22793,10000)
c,C=coeff(rho)
queue=[(0,0)]; count=0; maxdepth=0
while queue:
 n,d=queue.pop()
 a=ev(c,2*n+1,2**(d+1))
 if a > F(2,3)*(1+rho)*X/2**(d+1):
  count+=1;maxdepth=max(maxdepth,d);continue
 assert d<27,(n,d,a)
 queue.extend(((2*n,d+1),(2*n+1,d+1)))
print('Exact subintervals certifying positivity:',count,'maximum depth:',maxdepth)
c,C=coeff(F(11397,5000))
val=ev(C,21029,320000,True)
assert val < -F(1,10**8)
print('Exact negative witness at rho=2.2794, time-rate x=2.1029: PASS')
from math import factorial
u=F(5,2)
upper=sum(u**j/factorial(j) for j in range(11)) + (u**11/factorial(11))/(1-u/12)
assert upper<13
assert F(16)**7/factorial(7)>10000
assert F(2,32)+F(64,10000)+F(1,10000)<F(1,13)
print('Exact positive spectral-density tail at rho=2.2793: PASS')
