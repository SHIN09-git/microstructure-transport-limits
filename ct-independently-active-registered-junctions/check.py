from fractions import Fraction as F
from itertools import combinations_with_replacement

def z(a=0,b=0): return F(a),F(b)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sc(k,a): return k*a[0],k*a[1]
def neg(a): return sc(-1,a)
def cj(a): return a[0],-a[1]
def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def mul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a): return sc(1/dot(a,a),cj(a))

P=(z(2),z(3),z(4),z(5))
def g(u):
 return [add(inv(add(u,neg(p))),neg(inv(add(u,neg(P[0]))))) for p in P[1:]]
ij=list(combinations_with_replacement(range(3),2))
def term(u):
 a=g(u)
 return [dot(a[i],a[j]) for i,j in ij]
def rref_rank(arr):
 arr=[[F(x) for x in a] for a in arr]
 n=0
 for j in range(len(arr[0])):
  k=next((k for k in range(n,len(arr)) if arr[k][j]),None)
  if k is None: continue
  arr[n],arr[k]=arr[k],arr[n]
  row=arr[n]; p=row[j]
  for d in range(n+1,len(arr)):
   if arr[d][j]:
    c=arr[d][j]/p
    arr[d]=[x-c*y for x,y in zip(arr[d],row)]
  n+=1
  if n==len(arr): break
 return n

def pole_dots(u,c):
 dz=inv(add(u,neg(c)))
 px=mul(dz,dz)
 py=mul(z(0,1),px)
 return [dot(a,p) for p in (px,py) for a in g(u)]
centers=[z(F(-1,4),F(1,9)),z(F(1,5),F(-1,7))]
rows=[]
for a in range(-8,9):
 for b in range(-7,8):
  u=z(F(a,11),F(b,12))
  if dot(u,u)>=F(9,10) or any(dot(add(u,neg(c)),add(u,neg(c)))<F(1,50) for c in centers):
   continue
  rows.append(term(u)+[x for c in centers for x in pole_dots(u,c)]+[F(1)])
  if rref_rank(rows)==19:break
 else:continue
 break
assert rref_rank(rows)==19
print('Exact rank: 6 terminal + 2 locations x 2 dipole directions x 3 drives + area = 19')
print('Illustrative rational field calculations, not a physical apparatus or continuum verification.')
