from math import comb
from fractions import Fraction as F
for m in (3,7,15,31):
 h=F(1,2*m); r=[1+k*h for k in range(m+1)]
 w=[F((-1)**k*comb(m,k),2**(m-1)) for k in range(m+1)]
 assert sum(t for t in w if t>0)==1 and sum(w)==0
 assert sum(abs(sum(w[:j+1]))*h for j in range(m))==h
 for omega in (F(1,2),F(1),F(3),F(10)):
  real=sum(c*omega**2/(omega**2+t*t) for c,t in zip(w,r))
  imag=sum(c*omega*t/(omega**2+t*t) for c,t in zip(w,r))
  assert 0<real*real+imag*imag <= F(2,4**m)**2
 print('m',m,'certified wide-band error',F(2,4**m),'W1',h)
print('PASS')
