from fractions import Fraction as F
from itertools import product

def solve(A,b):
 A=[list(row)+[y] for row,y in zip(A,b)]
 for j in range(len(A)):
  k=next(k for k in range(j,len(A)) if A[k][j])
  A[j],A[k]=A[k],A[j]
  x=A[j][j];A[j]=[y/x for y in A[j]]
  for k in range(len(A)):
   if k!=j:
    x=A[k][j];A[k]=[y-x*z for y,z in zip(A[k],A[j])]
 return [row[-1] for row in A]

n=0
for U,R,g1,dg in product((F(-7,3),F(1,8),F(3)),(F(0),F(2,5),F(100)),(F(1,7),F(3)),(F(1,11),F(4))):
 g2=g1+dg
 v1=U/(1+g1*R);v2=U/(1+g2*R)
 assert (g2-g1)*v1*v2/(g2*v2-g1*v1)==U
 n+=1
R=[[F(3),F(1)],[F(1),F(4)]]; u=[F(3,7),F(-5,13)]
G=[(F(1,7),F(2,3)),(F(3,7),F(2,3)),(F(1,7),F(5,3))]
V=[solve([[F(i==j)+R[i][j]*g[j] for j in range(2)] for i in range(2)],u) for g in G]
I=[[g[j]*v[j] for j in range(2)] for g,v in zip(G,V)]
alpha=solve([[F(1)]*3]+[list(row) for row in zip(*I)],[F(1),F(0),F(0)])
assert [sum(a*v[j] for a,v in zip(alpha,V)) for j in range(2)]==u
print(f"PASS {n} exact two-load single-port de-embeddings")
print("PASS exact coupled-port unloading with three observations")
