from fractions import Fraction as F
from itertools import permutations,combinations
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def det(A):
 n=len(A); z=[F(0),F(0)]
 for p in permutations(range(n)):
  w=(F((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))),F(0))
  for i,j in enumerate(p):w=mul(w,A[i][j])
  for k in range(2):z[k]+=w[k]
 assert z[1]==0
 return z[0]
def matrix(w,S,L):
 return [[((a+b)/(x+y),(d-c)/(x+y)) for y,b,d in zip(w,L,S)] for x,a,c in zip(w,L,S)]
def both(w,S,L):
 return matrix(w,S,L),matrix(w,[-l/f for l,f in zip(L,w)],[s/f for s,f in zip(S,w)])
w=list(map(F,(1,2,4))); S=list(map(F,('1.90','2.48','3.20'))); L=list(map(F,('.91','1.21','1.47')))
A,B=both(w,S,L)
for X in (A,B):
 for i,j in combinations(range(3),2):assert min(X[i][i][0],X[j][j][0],det([[X[k][h] for h in [i,j]] for k in [i,j]]))>0
assert det(A)<0<det(B)
print('all pairwise determinants positive; full determinants',det(A),det(B))
S=[F(2)+sum(q*x*x/(x*x+r*r) for q,r in [(F(2),F(1)),(F(3),F(3))]) for x in w]
L=[x*F(1,3)+sum(q*x*r/(x*x+r*r) for q,r in [(F(2),F(1)),(F(3),F(3))]) for x in w]
A,B=both(w,S,L); assert det(A)>0 and det(B)>0
print('spring/dashpot positive control; full determinants strictly positive')
print('PASS')
