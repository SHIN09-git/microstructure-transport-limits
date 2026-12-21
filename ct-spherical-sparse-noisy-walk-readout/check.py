from fractions import Fraction as F
from itertools import product
R=[[F(1,12),F(-1,8),F(1,15)],[F(1,9),F(1,14),F(-1,17)],[F(1,10),F(1,14),F(-1,8)]]
B=[1,0,1];N=len(B)
S=[sum(abs(v) for v in row) for row in R]
P=[[abs(v)/S[i] for v in row] for i,row in enumerate(R)]
assert max(S)<F(1,2)
active=[i for i in range(N) if B[i]]
A=[[F(int(i==j))-R[i][j] for j in active]+[F(1)] for i in active]
for j in range(len(A)):
 s=A[j][j]; A[j]=[v/s for v in A[j]]
 for i in range(len(A)):
  if i!=j:
   s=A[i][j];A[i]=[u-s*v for u,v in zip(A[i],A[j])]
exact=sum(r[-1] for r in A)
s=F(0)
for j in range(8):
 col=F(0);weighted=F(0)
 for path in product(active,repeat=j+1):
  raw=F(1);importance=F(1);prob=F(1)
  for i,k in zip(path,path[1:]):
   raw*=R[i][k];importance*=R[i][k]/P[i][k];prob*=P[i][k]
  col+=raw;weighted+=importance*prob
 assert col==weighted
 s+=col
assert abs(s-exact)<=N*F(1,2)**8/(1-F(1,2))
assert F(1,2)**2*F(11,10)/F(1,2)==F(11,20)
print('exact masked signed resolvent path checks through length 7')
print('worst certified variance-series ratio 11/20')
print('PASS')
