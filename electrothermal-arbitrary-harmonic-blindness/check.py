from fractions import Fraction as F
from collections import defaultdict
def coefficients(M,sign):
 r={0:F(3),-1:F(1,2),1:F(1,2),-M:F(sign,2),M:F(sign,2)}
 u={0:F(1)}; result=[]
 # u stores r times the p-th thermal response, starting at r itself for p=0.
 u=r.copy()
 for p in range(1,M+1):
  n=defaultdict(F)
  for a,b in r.items():
   for k,v in u.items():n[a+k]+=b*v/(1+k*k+2*p)
  u=n
  result.append(u[0])
 return result
for M in range(2,8):
 a,b=coefficients(M,1),coefficients(M,-1)
 assert a[:-1]==b[:-1] and a[-1]>b[-1]
 print('spatial frequency',M,'identical through electrical order',2*M-1,'first distinguishing',2*M+1)
print('PASS')
