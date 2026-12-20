from math import sqrt
from cmath import cosh,sinh,tanh
def q(z,j,N):
 if j==1:
  F=tanh(sqrt(2)*z); U=lambda y,u:cosh(y*u)/cosh(y)
 else:
  y=sqrt(2)*z; F=1/tanh(y)-1/y
  U=lambda y,u:sinh(y*u)/(u*sinh(y)) if u else y/sinh(y)
 def integrand(i):
  u=i/N
  return u**(j-1)*U(sqrt(2)*z,u)*U(z,u)**2
 val=(integrand(0)+integrand(N)+sum((4 if i%2 else 2)*integrand(i) for i in range(1,N)))/(3*N)
 return F/sqrt(2)-z*val
def signal(w,gal,N):
 t=complex(0,w)**.5
 d=t*(q(t,1,N)+q(t,3,N)-2*q(2*t,3,N))
 if gal:
  Y=lambda z:2*z*(1/tanh(2*z)-1/(2*z))
  d=-d/(Y(sqrt(2)*t)*Y(t)**2)
 return abs(d)
for gal,w,lo,hi in [(False,5.4,.0786,.0788),(True,2.36,.00153,.00155)]:
 a=signal(w,gal,360);b=signal(w,gal,720)
 assert abs(a-b)<3e-8 and lo<b<hi
 assert all(b>signal(o,gal,720) for o in [.05,.2,30,100])
 print('current-controlled' if gal else 'boundary-controlled','dimensionless example',w,'magnitude',round(b,7))
print('PASS')
