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
def reg(u,R,which=None):
 v=R*R
 a=g(u)
 # The harmonic correction is -.5*u_i(R^2*z) on the unit Dirichlet disk.
 h=[sc(-v/2,x) for x in g(sc(v,u))]
 if which is None:which='inside' if dot(u,u)<v else 'outside'
 if which=='inside':
  return [-dot(a[i],h[j])-dot(a[j],h[i]) for i,j in ij]
 s=inv(u); refl=mul(s,s)
 # Derivative of Re conjugate(F_i(R^2/conjugate(z))).
 gs=[sc(-v,mul(refl,cj(x))) for x in g(sc(v,cj(s)))]
 b=[add(x,sc(F(1,2),y)) for x,y in zip(h,gs)]
 return [-dot(a[i],b[j])-dot(a[j],b[i]) for i,j in ij]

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
jump_only=[]
for k in range(-6,7):
 a=g(z(F(k,13)))
 jump_only.append([mul(a[i],a[j])[0] for i,j in ij])
assert rref_rank(jump_only)==5
print('In this example the single-point holomorphic products have rank 5 < 6')
rows=[]
for r in (F(1,3),F(1,2)):
 for u in (z(r),z(0,r),z(r*F(3,5),r*F(4,5))):
  a=g(u)
  normal=sc(1/r,u)
  tangent=(-normal[1],normal[0])
  un=[dot(x,cj(normal)) for x in a]
  ut=[dot(x,cj(tangent)) for x in a]
  aleft=reg(u,r,'inside')
  aright=reg(u,r,'outside')
  assert [b-c for b,c in zip(aleft,aright)]==[ut[i]*ut[j]-un[i]*un[j] for i,j in ij]
print('Exact inside-minus-outside trace relation checked at three points on each of two circles')
for a in range(-8,9):
 for b in range(-7,8):
  u=z(F(a,11),F(b,12))
  t=dot(u,u)
  if t>=F(9,10) or t in (F(1,9),F(1,4)):continue
  rows.append(term(u)+reg(u,F(1,3))+reg(u,F(1,2))+[F(1)])
  if rref_rank(rows)==19:break
 else:continue
 break
assert rref_rank(rows)==19
print('Exact point-evaluation rank: 6 terminal + 2*6 zonal power + area = 19')
print('This rational smooth bounded Dirichlet example does not simulate electrodes or a thermal camera.')
