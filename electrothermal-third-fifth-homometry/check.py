from fractions import Fraction as F
from collections import Counter
N=12
U={0,1,4,6}; V={0,1,3,7}
dist=lambda i,j:min((i-j)%N,(j-i)%N)
pair=lambda S:Counter((i-j)%N for i in S for j in S)
tri=lambda S:Counter((dist(i,j),dist(i,k)) for i in S for j in S for k in S)
assert pair(U)==pair(V)
d={k:tri(U)[k]-tri(V)[k] for k in set(tri(U))|set(tri(V)) if tri(U)[k]!=tri(V)[k]}
assert d=={(1,4):1,(1,2):-1,(5,2):1,(5,4):-1,(4,1):1,(2,1):-1,(2,5):1,(4,5):-1}
def G(x):
 w=[F(1),x/2]
 for n in range(2,7):w.append(x*w[-1]-w[-2])
 d=x*w[6]-2*w[5]
 return [w[dist(j,6)]/d for j in range(N)]
for s in map(F,(0,1,2)):
 x,y=3+2*s,3+4*s
 f,g=G(x),G(y)
 assert f[1]-f[5]==1/(x*x-3) and f[4]-f[2]==-1/(x*(x*x-3))
 def coeff(S):
  r=[1+(i in S) for i in range(N)]
  u=[sum(f[(i-j)%N]*r[j] for j in range(N)) for i in range(N)]
  v=[sum(g[(i-j)%N]*r[j] for j in range(N)) for i in range(N)]
  return sum(a*b for a,b in zip(r,u)),sum(a*b*c for a,b,c in zip(r,u,v))
 a,b=coeff(U),coeff(V)
 exact=-(x+y)/(x*y*(x*x-3)*(y*y-3))
 assert a[0]==b[0] and a[1]-b[1]==exact
 print('s',s,'matched third harmonic',a[0],'fifth-harmonic gap',exact)
print('PASS')
