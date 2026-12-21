from fractions import Fraction as F
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(a,x):return tuple(a*b for b in x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def det(a,b):return a[0]*b[1]-a[1]*b[0]
P=[(F(0),F(0)),(F(1),F(0)),(F(0),F(1))]
rho=F(5,4);s=F(5,4);d=(F(-2,31),F(1,23));sigma=F(3,2)
for j,p in enumerate(P):
 u=(F(2+j,13),F(3-j,11));z=F(3+j,17);zt=F(4+j,19)
 ut=add(mul(rho,u),d);f=mul(1/z,sub(p,u));ft=mul(rho/s**2,f)
 left=sub(add(ut,mul(zt,ft)),p)
 k=rho*(zt/z)/s**2
 right=sub(mul(k-rho,sub(p,u)),sub(mul(1-rho,p),d))
 assert left==right
print('Exact two-vector Robin comparison identity verified on unequal impedances.')
xy=[((F(2,3),F(-1,5)),(F(1,8),F(3,7))),((F(-3,7),F(3,5)),(F(5,17),F(9,22)))]
for x,y in xy:
 assert det(x,y)!=0
 for w in ((F(1,2),F(-5,8)),mul(3,x),mul(F(-8,3),y)):
  # Exact planar elimination: if both determinants vanish then w is zero.
  recon=mul(1/det(x,y),add(mul(det(w,y),x),mul(det(x,w),y)))
  assert recon==w
print('Noncollinear contact drops recover the vector offset by exact planar elimination.')
print('Arithmetic only; analytic continuation and inverse stability are not numerical claims.')
