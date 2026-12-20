from fractions import Fraction as F
pts=[(F(3),F(2)),(F(1),F(1)),(F(1),F(5,4)),(F(2),F(9))]
assert sorted(pts,key=lambda a:(a[0],-a[1]))==[pts[2],pts[1],pts[3],pts[0]]
a=[F(1,7),F(2,7),F(4,7)];b=[F(3,11),F(7,11),F(1,11)]
def conv(a,b):
 c=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
p=conv(a,b)
assert p==conv(b,a) and sum(p)==1
for i in range(len(p)):
 l=sum(p[i:])
 assert l>0
 z=[v/l for v in p[i:]]
 for j in range(len(z)):
  assert sum(z[j:])==sum(p[i+j:])/l
print("finite-mixture asymptotic order, commutative probability convolution and start conditioning")
print("PASS")
