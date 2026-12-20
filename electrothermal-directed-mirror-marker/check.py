from fractions import Fraction as F
N=6
r=[F(1+(i in (0,1,3))) for i in range(N)]
m=[r[-i%N] for i in range(N)]
def G(a,b):
 A=[[a if j==i else -F(3,2) if (j-i)%N==1 else -F(1,2) if (j-i)%N==N-1 else F(0) for j in range(N)]+[b[i]] for i in range(N)]
 for i in range(N):
  k=next(k for k in range(i,N) if A[k][i]);A[i],A[k]=A[k],A[i]
  t=A[i][i];A[i]=[z/t for z in A[i]]
  for j in range(N):
   if j==i:continue
   c=A[j][i];A[j]=[a-c*b for a,b in zip(A[j],A[i])]
 return [u[-1] for u in A]
def coeff(s,r):
 a=G(3+2*s,r)
 b=G(3+4*s,[r[i]*a[i] for i in range(N)])
 return sum(x*y for x,y in zip(r,a)),sum(x*y for x,y in zip(r,b))
def expected(s):
 D=(2*s+5)*(4*s+5)*(16*s*s+32*s+19)*(16*s*s+64*s+67)*(64*s*s+64*s+19)*(64*s*s+128*s+67)
 return 8*s*(13312*s**4+69120*s**3+128688*s**2+102384*s+30133)/D
for s in map(F,range(11)):
 x,y=coeff(s,r),coeff(s,m)
 assert x[0]==y[0] and x[1]-y[1]==expected(s)
w2=F(102384,69120)
assert w2==F(237,160) and 13312*w2*w2-128688*w2+30133==F(-6563911,50)
print('common numerator identity at 11 exact arguments; no zero for positive imaginary frequency')
print('zero DC fifth gap, positive-real s=1 contrast', expected(F(1)))
print('PASS')
