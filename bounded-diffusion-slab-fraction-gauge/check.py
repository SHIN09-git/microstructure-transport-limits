from fractions import Fraction as F
def decomp(eta,mode):
 K=len(eta)-2
 q=[F(0)]*(K+1);q[K]=eta[K+1]/2
 if mode=='min':
  for k in range(K):q[k]=max(0,2*(q[k-1] if k else 0)-eta[k])
 else:
  for k in range(K,0,-1):q[k-1]=(eta[k]+q[k])/2
 p=[eta[k]+q[k]-2*(q[k-1] if k else 0) for k in range(K+1)]
 assert min(q+p)>=0 and 2*q[K]==eta[K+1]
 return p,q
for K in range(0,6):
 eta=[F(0)]*(K+2);eta[K]=F(1)
 a,b=decomp(eta,'min');c,d=decomp(eta,'max')
 assert sum(b)==0 and sum(d)==1-F(1,2**K) and sum(c+d)==1
 assert sum(F(1,2**i)*(x-y) for i,(x,y) in enumerate(zip(a,c)))==0
 print('dyadic depth',K,'sharp slab fraction width',sum(d)-sum(b))
p=[F(2),F(0),F(3)];q=[F(1),F(2),F(3)]
e=[p[k]+q[k]-2*(q[k-1] if k else 0) for k in range(len(p))]+[2*q[-1]]
_,lo=decomp(e,'min');_,hi=decomp(e,'max')
assert all(a<=b<=c for a,b,c in zip(lo,q,hi))
print('PASS')
