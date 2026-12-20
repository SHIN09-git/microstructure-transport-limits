from fractions import Fraction as F
import math
H0,H1=F(3,2),F(11,7)
def bounds(x):
 if x>=1:return (H0-1/x,H1)
 return (F(0),x)
Ts=(1,10**6);Us=(10**3,10**9)
for j,x in enumerate((F(1,10**8),F(1,10**5),F(1,100),F(10))):
 a=[bounds(t*x) for t in Ts];b=[bounds(u*x) for u in Us]
 lo=F(3,2)*sum(x[0] for x in a)-sum(x[1] for x in b)
 hi=F(3,2)*sum(x[1] for x in a)-sum(x[0] for x in b)
 if j%2==0:assert hi<0
 else:assert lo>0
def root(L,a,b):
 lo,hi=0.,L/max(a+b,.1)+L+1
 def H(x):return x*(math.atan(a*x)+math.atan(b*x))
 while H(hi)<L:hi*=2
 for _ in range(55):
  x=(hi+lo)/2
  if H(x)<L:lo=x
  else:hi=x
 return (lo+hi)/2
def det(A):
 return sum(A[0][i]*(A[1][(i+1)%3]*A[2][(i+2)%3]-A[1][(i+2)%3]*A[2][(i+1)%3]) for i in range(3))
for Ls in ((1,2,3),(1.1,1.2,19),(.01,2,9)):
 signs=[]
 for a in (.001,.99):
  J=[]
  for L in Ls:
   x=root(L,a,1.)
   J.append([(math.atan(a*x)+math.atan(x))/x,a/(1+(a*x)**2),1/(1+x*x)])
  signs.append(det(J))
 assert signs[0]>0>signs[1],(Ls,signs)
print("four exact arctangent sign brackets and illustrative orientation flips")
print("PASS")
