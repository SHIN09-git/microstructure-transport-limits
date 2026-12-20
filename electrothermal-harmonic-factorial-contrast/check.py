from fractions import Fraction as F
from collections import defaultdict
from math import factorial,prod,comb
def coeff(M,sign,s):
 r={0:F(3),1:F(1,2),-1:F(1,2),M:F(sign,2),-M:F(sign,2)}
 u=r.copy()
 for p in range(1,M+1):
  v=defaultdict(F)
  for a,b in r.items():
   for k,c in u.items():v[a+k]+=b*c/(1+k*k+2*p*s)
  u=v
 return u[0]
def weight(M,s):
 return sum(1/prod(F(1+(p if p<=l else p-1-M)**2+2*p*s) for p in range(1,M+1)) for l in range(M+1))
for M in range(2,8):
 for s in (0,1,3):
  assert coeff(M,1,s)-coeff(M,-1,s)==4*F(1,2)**(M+1)*weight(M,s)
 assert sum(F(1,(factorial(l)*factorial(M-l))**2) for l in range(M+1))==F(comb(2*M,M),factorial(M)**2)
 print('order',2*M+1,'exact word/recursion agreement; zero-frequency weight',weight(M,0))
print('PASS')
