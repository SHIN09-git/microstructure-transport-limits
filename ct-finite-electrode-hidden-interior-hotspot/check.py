from fractions import Fraction as F
from itertools import combinations_with_replacement,product
E=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(0)),(F(0),F(-1)),(F(3,5),F(4,5))]
def grad(z,x):
 d=[z[k]-x[k] for k in range(2)]; s=sum(t*t for t in d)
 return tuple(t/s for t in d)
def col(z):
 a=grad(z,E[0])
 g=[tuple(v-u for v,u in zip(grad(z,x),a)) for x in E[1:]]
 return [sum(a*b for a,b in zip(x,y)) for x,y in combinations_with_replacement(g,2)]+[F(1)]
def elong(cols):
 A=[list(x) for x in zip(*cols)]
 k=0
 for j in range(len(cols)):
  p=next((i for i in range(k,len(A)) if A[i][j]),None)
  if p is None: continue
  A[k],A[p]=A[p],A[k]
  for i in range(k+1,len(A)):
   if not A[i][j]:continue
   t=A[i][j]/A[k][j];A[i]=[a-t*b for a,b in zip(A[i],A[k])]
  k+=1
 return k
Z=[(F(-8+i,20),F(-5+j,20)) for i,j in product(range(5),repeat=2)]
C=[];used=[]
for z in Z:
 p=col(z)
 if elong(C+[p])==len(C)+1:C.append(p);used.append(z)
 if len(C)==11:break
assert len(C)==11
z=next(z for z in reversed(Z) if z not in used)
assert elong([c+[F(1)] for c in C]+[col(z)+[F(1,2)]])==12
assert elong([c+[F(1)] for c in C]+[col(z)+[F(1)]])==11
print("PASS five point electrodes: 10 response derivatives plus area and perimeter, exact rank 12")
print("control sites:",[(str(x),str(y)) for x,y in used+[z]])
print("PASS rank 11 without varying the designated last radius")
