from fractions import Fraction as F
from math import sin,pi
a,b=F(4),F(1);p=F(1,3)
A=a*(1-p)+b*p;H=1/((1-p)/a+p/b)
def frac(K):return (a-K)/(a-b)
assert frac(A)==p and b*frac(H)/H==p
for j in (8,16,32):
 w=F(1,j)
 assert w*w*w==w*(w*w)
 n=32*j;ans=0
 sh=[float(w)*sin(2*pi*(i+.5)/128)/2 for i in range(128)]
 for l in range(n):
  y=(l+.5)/n
  p=sum(abs(y-.5-d)<float(w)/2 for d in sh)
  ans+=min(p,128-p)
 assert F(ans,128*n)>w/6
print("endpoint phase-fraction identities and bounded-perimeter stripe mismatch")
print("PASS")
