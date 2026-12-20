from fractions import Fraction as Q
from math import isqrt
import sympy as s
t,A,h,u=s.symbols('t A h u')
O=t*(A-t)/(4*(t-1))
H=t*(t+A-2)/(2*(t-1)*(2-t))
P=2*A*A+A*t**3-6*A*t+4*A+t**3-6*t*t+12*t-8
assert s.cancel(s.diff(s.diff(H,t)/s.diff(O,t),t)/s.diff(O,t)+16*(t-1)**3*P/((t-2)**3*(A+t*t-2*t)**3))==0
assert s.expand(P.subs({A:1+h,t:1+u})-(2*h*h+h*u**3+3*h*(u*u-u+1)+2*u**3))==0
q=1/H
G=(A+1)*t*t-4*t+4-2*A
J=-A*A+2*A*t-2*A+t*t-4*t+4
assert s.cancel(s.diff(q,t)+2*G/(t*t*(A+t-2)**2))==0
assert s.cancel(s.diff(O*q,t)-J/(2*(A+t-2)**2))==0
assert s.expand(G.subs(t,A)-(A-1)*(A*A+2*A-4))==0
assert s.expand(J.subs(t,A)-2*(A-2)*(A-1))==0
print("Exact phase-curvature and two-sample sign factors: PASS")
def con(x):return Q(x),Q(x)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def neg(y):return -y[1],-y[0]
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z),max(z)
def div(x,y):
 assert y[0]>0
 return mul(x,(1/y[1],1/y[0]))
def sqrt(x):
 D=10**22
 def rd(a):
  z=a*D**2;return Q(isqrt(z.numerator//z.denominator),D)
 assert x[0]>0
 return rd(x[0]),rd(x[1])+Q(1,D)
def mode(w):
 g=Q(17,64)-w*w
 d=sqrt(con(g*g+w*w))
 u=sqrt(div(add(d,con(g)),con(2)))
 v=div(con(w),mul(con(2),u))
 R=div(add(u,mul(con(w),v)),d)
 I=div(sub(v,mul(con(w),u)),d)
 sin=div(I,sqrt(add(mul(R,R),mul(I,I))))
 assert sin[0]>Q(215,1000)
 return div(mul(con(w),R),I)
H1,H2,H3=map(mode,(Q(1,2),Q(1),Q(2)))
D=sub(add(mul(con(Q(4,5)),H1),mul(con(Q(1,5)),H3)),H2)
assert D[0]>Q(21,1000)
p=Q(1,5000)
assert 2*p/(Q(215,1000)-p)**2 < Q(9,1000)
assert D[0] > 2*Q(9,1000)
print("Exact 3-phase gap > 0.021 and noise allowance at 1/5000 rad: PASS")
