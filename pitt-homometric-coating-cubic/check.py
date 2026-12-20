#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
from collections import Counter
A=(0,1,4,6);B=(0,1,3,7);N=256;Q=10**12
assert Counter((x-y)%12 for x in A for y in A)==Counter((x-y)%12 for x in B for y in B)
def at(q,n):return sum((-1)**j*F(1,(2*j+1)*q**(2*j+1)) for j in range(n))
piL=F(314159265358979,10**14);piU=F(314159265358980,10**14)
assert piL < 16*at(5,20)-4*at(239,7) < 16*at(5,21)-4*at(239,6) < piU
a=F(1732050807568877,10**15)
assert a*a<3<(a+F(1,10**15))**2
h=F(1,2);r=a/2
R=[(1,0),(r,-h),(h,-r),(0,-1),(-h,-r),(-r,-h),(-1,0),(-r,h),(-h,r),(0,1),(h,r),(r,h)]
def trunc(x):return (x*Q).__floor__()
def cfs(A):
  def q(n):
    if n==0:return (0,0)
    X=Y=0
    for j in A:
      a,b=R[(j*n)%12];c,d=R[((j+1)*n)%12];X+=a-c;Y+=b-d
    return trunc(F(Y)/(2*piL*n)),trunc(-F(X)/(2*piL*n))
  V={n:q(n) for n in range(-2*N,2*N+1)}
  U={}
  for n in range(-N,N+1):
    d=Q+isqrt((1+n*n)*Q*Q)
    x,y=V[n]
    U[n]=(int(F(x*Q,d)),int(F(y*Q,d)))
  res=0
  for i,(a,b) in U.items():
    for j,(c,d) in U.items():
      x,y=V[-i-j];res+=(a*c-b*d)*x-(a*d+b*c)*y
  return F(res,Q**3)
u,v=cfs(A),cfs(B)
e=F(2*N*5,Q)
rounding=e*(10+e)+F(3,Q)*(5+e)**2
tail=F(4,15)*F(11,10*4096)
upper=u-v+2*(rounding+tail)
eta=F(1,1000)
assert upper < -F(1,10000)
assert 2*eta/(81*(1-eta/3)) < F(1,10000)
print('exact 12-cycle difference multisets identical; continuous Fourier powers identical')
print(f'finite cubic centers {float(u):.10f}, {float(v):.10f}; certified J_A-J_B upper {float(upper):.10f}')
print('strict finite-contrast cubic distinction, η=1/1000: PASS')
