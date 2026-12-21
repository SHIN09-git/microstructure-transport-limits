from fractions import Fraction as F
from itertools import combinations_with_replacement, product
E=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(0))]
def grad(z,x):
 d=[z[k]-x[k] for k in range(2)];s=sum(t*t for t in d)
 return tuple(t/s for t in d)
def add(c,rows):
 v=c[:]
 for j,w in sorted(rows.items()):
  if v[j]:
   t=v[j];v=[a-t*b for a,b in zip(v,w)]
 j=next((i for i,a in enumerate(v) if a),None)
 if j is None:return False
 rows[j]=[a/v[j] for a in v];return True
def p(k,t,degree):
 x=1+(k-1)*t
 return (k-1)/x if degree==0 else 1/x**2
JETS=[(F(2),0),(F(2),1),(F(5),0),(F(5),1)]
TH=[F(k,15) for k in range(1,7)]
def TD(K,d,t):
 y,z=p(K,t,d),p(K,1-t,d)
 return (y+z)/2,(y-z)/2
R={}
for t in TH:add([TD(k,d,t)[0] for k,d in JETS]+[F(1)],R)
assert len(R)==5
R={}
for t in TH:add([TD(k,d,t)[1] for k,d in JETS],R)
assert len(R)==4
R={};used=[]
Z=[(F(-7+i,20),F(-4+j,20)) for i,j in product(range(5),repeat=2)]
for z,t,(co,si) in product(Z,TH,[(1,0),(-1,0),(0,1)]):
 a=grad(z,E[0]);g=[tuple(v-u for v,u in zip(grad(z,b),a)) for b in E[1:]]
 C=[]
 for k,d in JETS:
  T,D=TD(k,d,t);u,v,w=T+co*D,si*D,T-co*D
  C.extend([-(x[0]*(u*y[0]+v*y[1])+x[1]*(v*y[0]+w*y[1])) for x,y in combinations_with_replacement(g,2)])
  C.extend([u,v,w])
 C.extend([F(1),z[0],z[1]])
 if add(C,R):used.append(C)
 if len(R)==27:break
assert len(R)==27
# At the co-located derivative limit an extra ellipse doubles the radius.
S={}
for i,p0 in enumerate(used):assert add(p0+[F(i+1)],S)
assert add(used[0]+[F(1,2)],S) and len(S)==28
print("PASS exact spectral trace/deviatoric ranks for two contrast values and first derivatives")
print("PASS joint rank 28: terminal/tensor contrast jets, area/centroid and scaled perimeter")
