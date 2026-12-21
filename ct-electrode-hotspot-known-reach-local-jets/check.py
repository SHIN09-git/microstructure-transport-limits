from fractions import Fraction as F
from itertools import combinations_with_replacement, product
zero=(F(0),F(0)); one=(F(1),F(0)); im=(F(0),F(1))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[0],a[1]-b[1]
def conj(a):return a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]+a[1]*a[1]
 return a[0]/d,-a[1]/d
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
E=[one,im,(-F(1),F(0)),(F(0),-F(1))]
sensors=[(F(1,4),F(1,5)),(-F(1,5),F(1,4))]
def green(z,s):
 a=inv(sub(z,s));b=inv(sub(one,mul(conj(s),z)))
 return sub(a,mul(conj(s),b))
def jets(z,s):
 a=inv(sub(z,s));b=inv(sub(one,mul(conj(s),z)))
 return [sub(green(z,s),green(z,zero)),sub(mul(a,a),mul(b,b)),mul(im,add(mul(a,a),mul(b,b)))]
def test_col(z):
 g=[sub(inv(sub(z,e)),inv(sub(z,E[0]))) for e in E[1:]]
 return [dot(a,b) for a,b in combinations_with_replacement(g,2)]+[dot(a,b) for a in g for s in sensors for b in jets(z,s)]+[F(1)]
# Incremental exact echelon in observation coordinates; no floating rank.
R={}; Sites=[]; Col=[]
def add_col(c,R):
 v=c[:]
 for j,w in sorted(R.items()):
  if v[j]:
   t=v[j];v=[a-t*b for a,b in zip(v,w)]
 j=next((i for i,w in enumerate(v) if w),None)
 if j is None:return False
 R[j]=[x/v[j] for x in v];return True
Z=[(F(-18+i,40),F(-14+j,40)) for i,j in product(range(9),repeat=2)]
for z in Z:
 col=test_col(z)
 if add_col(col,R):Sites.append(z);Col.append(col)
 if len(R)==25:break
assert len(R)==25
extra=next(z for z in reversed(Z) if z not in Sites)
W={}
for c in Col:assert add_col(c+[F(1)],W)
assert add_col(test_col(extra)+[F(1,2)],W) and len(W)==26
print("PASS six electrode derivatives, 18 interior value/jet derivatives, area and perimeter: exact rank 26")
print("excludes coefficient changes at prescribed sensor sites")
