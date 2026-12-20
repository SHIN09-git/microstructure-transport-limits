from fractions import Fraction as F
def rank(A,n):
 A=[list(map(F,r)) for r in A];s=0
 for j in range(n):
  t=next((k for k in range(s,len(A)) if A[k][j]),None)
  if t is None:continue
  A[t],A[s]=A[s],A[t];q=A[s][j];A[s]=[x/q for x in A[s]]
  for k in range(s+1,len(A)):
   c=A[k][j];A[k]=[x-c*y for x,y in zip(A[k],A[s])]
  s+=1
 return s
for m in (2,3,5,8):
 for J in range(2,2*m+1):
  p=(2*m+J-1)//J-1
  def rows(L):
   return [[(a//2)**k if a%J==i else 0 for a in range(2*m)]
           for i in range(J) for k in range(L+1)]
  assert rank(rows(p),2*m)==2*m and rank(rows(p-1),2*m)<2*m
 print('pair count',m,'optimal ranks verified at all',2*m-1,'nontrivial pattern budgets')
print('PASS')
