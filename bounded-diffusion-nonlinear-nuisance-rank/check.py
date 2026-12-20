from fractions import Fraction as F
from itertools import product,permutations
def mul(a,b):
 q=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):q[i+j]+=x*y
 return q
def solve(p,j,R):
 q=[F(0)]*(len(p)+1)
 for k,t in enumerate(p):q[k+1]=t*R*R/F((2*k+2)*(2*k+j))
 q[0]=-sum(q[1:]);return q
def integ(p,j,R):return R*sum(x/F(2*k+j) for k,x in enumerate(p))
def data(j,R,N=5):
 u=[[F(1)]]
 for _ in range(N-1):u.append(solve(u[-1],j,R))
 linear=[integ(v,j,R) for v in u]
 triple=[]
 for k in range(N):
  val=F(0)
  for i,l,m in product(range(k+1),repeat=3):
   if i+l+m==k:val+=2**i*integ(mul(u[i],mul(u[l],u[m])),j,R)
  triple.append(val)
 return [2**(i+1)*linear[i] for i in range(N)],[2**i*linear[i]-triple[i] for i in range(N)]
S,L,B=data(3,1),data(1,1),data(3,2)
M=[(S[0][k], L[0][k], S[1][k], L[1][k],-2*B[1][k]) for k in range(5)]
assert all(S[0][k]+L[0][k]==2*B[0][k] for k in range(5))
def det(A):
 n=len(A); out=F(0)
 for p in permutations(range(n)):
  v=F((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n)))
  for i,j in enumerate(p):v*=A[i][j]
  out+=v
 return out
D=det(M); C=det([a[:2] for a in M[:2]])
assert D==F(-137101312,25633724484375) and C==F(-32,45)
print('5 coefficient full determinant',D)
print('2 nuisance-only leading determinant',C)
print('PASS')
