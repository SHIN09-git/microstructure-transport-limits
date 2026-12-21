from fractions import Fraction as F
from itertools import product

def matmul(A,B):
 return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def transfer(sig,c,s):
 return [[c,s/sig],[-sig*s,c]]
def determinant(A):
 return A[0][0]*A[1][1]-A[0][1]*A[1][0]
for k in [2,3,5,9,23,100]:
 K=F(k*k)
 for cos_sign in (-1,1):
  c=cos_sign*(K-1)/(K+1); s=2*F(k)/(K+1)
  assert c*c+s*s==1 and s>0
  P=matmul(transfer(F(1),c,s), transfer(K,c,s))
  assert P[0][0]+P[1][1]==-2 and determinant(P)==1
  B=[[P[i][j]+int(i==j) for j in range(2)] for i in range(2)]
  assert determinant(B)==0 and any(B[i][j] for i,j in product(range(2),repeat=2))
print('First and second exponents: exact antiperiodic rank-one match for 6 rational contrasts')

# Verify the purely algebraic energy cross-cancellation. Here p_1=0,
# but q_1 may be nonzero; source-free core passivity controls all reflected modes.
L=[F(1,7),F(13,7),F(2),F(15,7)]
p=[F(0),F(5,19),F(-3,17),F(2,9)]
q=[F(1,6),F(-3,11),F(2,13),F(1,44)]
def e(x): return sum(l*y*y for l,y in zip(L,x))
flux=sum(l*(a-b)*(a+b) for l,a,b in zip(L,p,q))
assert flux==e(p)-e(q)
assert flux>0 and e(q)<e(p)
print('Passive-core annular mode identity verified with a nonzero reflected lowest mode')
print('Reproducibility checks finite transfer/energy arithmetic, not a numerical boundary solve.')
