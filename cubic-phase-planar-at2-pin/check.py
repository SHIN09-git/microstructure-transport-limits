from fractions import Fraction as Q
from collections import defaultdict
def mul(a,b):
 return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conv(a,b):
 c=defaultdict(lambda:(Q(0),Q(0)))
 for i,u in a.items():
  for j,v in b.items():
   z=mul(u,v)
   c[i+j]=(c[i+j][0]+z[0],c[i+j][1]+z[1])
 return c
h=Q(1,2); t=(h,0)
b1={-2:t,-1:t,1:t,2:t}
b2={-2:(0,h),-1:t,1:t,2:(0,-h)}
assert {k: u*u+v*v for k,(u,v) in b1.items()}=={k:u*u+v*v for k,(u,v) in b2.items()}
moment=lambda b:conv(conv(b,b),b)[0]
assert moment(b1)==(Q(3,4),0)
assert moment(b2)==(0,0)
assert Q(1,2)*(moment(b1)[0]-moment(b2)[0])==Q(3,8)
print("Power, third moment, and endpoint cubic separation: 3/8 (exact)")
