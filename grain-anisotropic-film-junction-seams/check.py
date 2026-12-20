
from fractions import Fraction as F

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mul(A,x): return tuple(dot(row,x) for row in A)
def plus(a,b): return tuple(x+y for x,y in zip(a,b))
A=((F(2),F(1,3),F(1,4)),(F(1,3),F(3,2),F(-1,5)),(F(1,4),F(-1,5),F(2)))
B=tuple(tuple(x-(i==j) for j,x in enumerate(row)) for i,row in enumerate(A))
q=F(3,7),F(5,8),F(-13,11)
bq=mul(B,q)
det=A[0][0]*A[1][1]-A[0][1]**2
u=(-(A[1][1]*bq[0]-A[0][1]*bq[1])/det,
   -(-A[1][0]*bq[0]+A[0][0]*bq[1])/det,F(0))
l=plus(mul(A,u),bq)
assert l[:2]==(0,0)
m=dot(q,bq)+dot(u,bq)
for v in [(F(0),F(0),F(0)),(F(7,8),F(-9,7),F(2,3)),u]:
    w=tuple(x-y for x,y in zip(v,u))
    assert dot(v,v)+dot(plus(q,v),mul(B,plus(q,v)))==m+dot(w,mul(A,w))+2*l[2]*w[2]
m1,m2=F(2),F(1,2)
u1,u2=1/m1-1,1/m2-1
assert abs(u1-u2)==abs(m1-m2)==F(3,2)
assert F(2,2)*abs(u1-u2)**2==F(9,4)
assert ((1-1/m1)+(1-1/m2))/2==F(-1,4)
assert ((m1-1)+(m2-1))/2==F(1,4)
print("anisotropic quadratic completion with cross-axis terms: exact")
print("two flat material seams: logarithmic coefficients times pi*sigma = +9/4, -9/4")
print("first-order coefficients times sigma = -1/4 tangential, +1/4 normal")
