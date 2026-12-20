from fractions import Fraction as F
from itertools import product
from collections import Counter
N=36
S={0,1,3,4,12,15,19,22,24,27}
T={0,3,4,7,12,15,22,24,25,27}
D=lambda A,k:Counter(tuple((t-u)%N for t in zs) for u in A for zs in product(A,repeat=k-1))
assert all(D(S,k)==D(T,k) for k in (1,2,3)) and D(S,4)!=D(T,4)
assert not any({(s*a+b)%N for a in S}==T for s in (-1,1) for b in range(N))
def G(x):
 w=[F(1),F(x,2)]
 for j in range(2,N//2+1):w.append(x*w[-1]-w[-2])
 den=x*w[-1]-2*w[-2]
 return [w[N//2-min(j,N-j)]/den for j in range(N)]
def response(A,s):
 r=[1+(i in A) for i in range(N)];u=list(map(F,r));out=[]
 for j in range(1,4):
  g=G(3+2*j*s)
  u=[r[i]*sum(g[(i-k)%N]*u[k] for k in range(N)) for i in range(N)]
  out.append(sum(u))
 return out
for s,e in [(0,F(46678,8398323)),(1,F(275394904154,64508965084256121))]:
 a,b=response(S,s),response(T,s);d=[u-v for u,v in zip(a,b)]
 assert d==[0,0,e]
 print('s',s,'matching third and fifth; seventh gap',d[-1])
print('PASS')
