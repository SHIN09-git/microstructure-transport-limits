from fractions import Fraction as F
from math import prod

g=F(1,2)
c=[F(x) for n in range(26) for x in (2*n+g,2*n+2-g,2*n+2)]
def pow2(q):
 assert q.denominator==1
 return F(2)**q.numerator

def weights(roots):
 p=[F(1)]
 for z in roots:
  v=[F(0)]*(len(p)+1)
  for i,x in enumerate(p):
   v[i]-=z*x; v[i+1]+=x
  p=v
 base=sum(p)
 p=[x/base for x in p]
 assert sum(p)==1
 assert sum(abs(x) for x in p)==prod((1+z)/abs(1-z) for z in roots)
 assert all(sum(x*z**i for i,x in enumerate(p))==0 for z in roots)
 return p

for m in (1,2,5,10,20):
 mu=[2*(l-g) for l in c[1:m+1]]
 nu=[-2*(l+g) for l in c[:m]]
 roots=[pow2(q) for q in mu+nu]
 w=weights(roots)
 def eqdata(j):
  r=F(13,17)
  return r+sum(F(i+1,7)*z**j for i,z in enumerate(roots))
 assert sum(a*eqdata(j) for j,a in enumerate(w))==F(13,17)
 amp=sum(abs(x) for x in w)
 assert amp<F(271,50)
 print('canceled per sign',m,'weights L1',f'{float(amp):.9f}')

# Stress distinguishing sign of the optimal projector rather than diagonal powers only.
A=[F(2,3),F(-1,4)]
Q=lambda x:sum(a*y for a,y in zip(A,x))**2
a,b,c12=Q([1,0]),Q([0,1]),Q([1,1])
assert (c12-a-b)/2==A[0]*A[1]
assert Q([1,0])==F(4,9) and Q([0,1])==F(1,16)
print('Three polarized power reads exactly identify the signed cross term for a rank-one example.')
print('Finite coefficient checks only, not instrument or PDE convergence certificates.')
