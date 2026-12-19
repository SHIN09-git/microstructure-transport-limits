from fractions import Fraction as F
from itertools import product
w=F(1,256); r=F(1,10**10)
P=[(8,-1),(17,0),(15,8),(16,17),(32,15),(64,17),
   (96,15),(112,17),(113,8),(111,0),(120,-1),(124,1)]
N=[(0,1),(-1,0),(1,0),(0,-1),(0,1),(0,-1),
   (0,1),(0,-1),(-1,0),(1,0),(0,1),(0,-1)]
def corners(p,n):
 i=0 if n[0] else 1
 j=1-i
 out=[]
 for d,z in product((-F(1,4),F(1,4)),repeat=2):
  q=list(map(F,p));q[j]+=d;out.append(tuple(q)+(z,))
 return out
def dot(n,q,p):
 return sum(F(n[i])*(q[i]-p[i]) for i in range(2))
def check(p,n,q,m,box):
 a=corners(p,n); b=corners(q,m)
 box=tuple(box)+((-1,1),)
 assert all(all(lo<=t<=hi for t,(lo,hi) in zip(v,box)) for v in a+b)
 for u,v in product(a,b):
  assert all(not (u[i]==v[i] and u[i] in box[i]) for i in range(3))
  assert dot(n,v,u)>=F(1,2) and dot(m,u,v)>=F(1,2)
  assert sum(((u[i]-v[i])*w)**2 for i in range(3))<4
first=((0,17),(-1,1)); elbow=((15,17),(-1,17))
mid=((15,113),(15,17)); re=((111,113),(-1,17)); last=((111,128),(-1,1))
boxes=[first,elbow,elbow,mid,mid,mid,mid,re,re,last,last]
for j,box in enumerate(boxes):check(P[j],N[j],P[j+1],N[j+1],box)
check(P[-1],N[-1],(264,-1),N[0],((120,270),(-1,1)))
check((-64,0),(1,0),P[0],N[0],((-64,16),(-1,1)))
check(P[-1],N[-1],(192,0),(-1,0),((120,192),(-1,1)))
assert 32*F(2,24)<14
for axis in range(3):
 o=[i for i in range(3) if i!=axis]
 def plus(n):
  j=n[axis]%4; a,b=(n[i]%4 for i in o)
  return j==0 or (a<2 and b<2) or (j==2 and a>=2 and b>=2)
 S=list(product(range(4),repeat=3))
 assert sum(plus(n) for n in S)==32
 for n in S:
  for i in range(3):
   m=list(n);m[i]=(-n[i] if i==axis else 1-n[i])%4
   assert plus(n)==plus(m)
 assert all(plus(tuple(j if i==axis else 0 for i in range(3))) for j in range(4))
 assert all(plus(n) for n in S if n[axis]==0)
strong_times_pi=w**6/(64*16*49)
weak_const=512*(64*F(22,7)+48)
assert weak_const<150000
ratio=strong_times_pi/(F(22,7)*150000*r**3)
assert ratio>100000
print("exact rational geometry: 12 wall patches; all neighboring chords interior and n dot d >= w/2")
print("exact orientation counts: 32 of 64 wide for each axis in each pore")
print("opaque-core slope budget: 8/3 < required transverse separation 14")
print("strong conductance times pi*N >=",strong_times_pi)
print("weak coefficient <150000; r=1e-10 yields transmission ratio greater than 100000 for every N")
