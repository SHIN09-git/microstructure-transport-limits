from fractions import Fraction as Q
from math import isqrt
import sympy as s
x,y,A=s.symbols('x y A')
B=lambda t:2*(t*t-1)*(2-t*t)/(t*(t**4-2*t*t+A))
R=lambda t:t*(t*t+A-2)/(t**4-2*t*t+A)
O=lambda t:t*t*(A-t*t)/(4*(t*t-1))
f=(B(x)-B(y))*(O(y)*B(y)-O(x)*B(x))-(R(x)-R(y))**2
g=-(x-y)**2*(A+x*x*y*y-x*x-y*y)*(A*x*y+x*x*y*y-2*x*x-2*y*y+4)/(x*y*(A+x**4-2*x*x)*(A+y**4-2*y*y))
assert s.cancel(f-g)==0
print("Exact two-frequency factorization: PASS")
def con(x):
 return (Q(x),Q(x))
def add(x,y):
 return (x[0]+y[0],x[1]+y[1])
def neg(y):
 return (-y[1],-y[0])
def sub(x,y):
 return add(x,neg(y))
def mul(x,y):
 z=[a*b for a in x for b in y];return (min(z),max(z))
def div(x,y):
 assert y[0]>0
 return mul(x,(1/y[1],1/y[0]))
def sqrt(x):
 Q0=10**22
 def rd(a):
  z=a*Q0**2
  return Q(isqrt(z.numerator//z.denominator),Q0)
 assert x[0]>0
 return (rd(x[0]),rd(x[1])+Q(1,Q0))
def mode(w):
 g=Q(17,64)-w*w
 d=sqrt(con(g*g+w*w))
 u=sqrt(div(add(d,con(g)),con(2)))
 v=div(con(w),mul(con(2),u))
 R=div(add(u,mul(con(w),v)),d)
 B=div(sub(v,mul(con(w),u)),mul(con(w),d))
 return R,B
R1,B1=mode(1);R2,B2=mode(2)
U=sub(B1,B2); V=sub(mul(con(4),B2),B1); D=sub(R1,R2)
N=sub(mul(U,V),mul(D,D))
assert N[1]<Q(-64,100000)
assert max(map(abs,U))<Q(279,1000)
assert max(map(abs,V))<Q(75,1000)
assert max(map(abs,D))<Q(147,1000)
d=Q(1,2500); u=Q(3,2)*d;v=3*d; z=2*d
margin=Q(279,1000)*v+Q(75,1000)*u+u*v+2*Q(147,1000)*z+z*z
assert margin<Q(617,1000000) and N[1]+margin<0
print("Exact negative margin N < -0.00064: PASS")
print("Exact two-quadrature noise tolerance at 1/2500: PASS")
