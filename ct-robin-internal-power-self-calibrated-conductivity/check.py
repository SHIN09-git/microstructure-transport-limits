from fractions import Fraction as F
from itertools import product
def v(a,b):return F(a),F(b)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def mul(c,x):return tuple(c*a for a in x)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def J(x):return (-x[1],x[0])

for a,b,c in [(F(3,2), F(-1,3),F(2,5)),(F(1,2),F(0),F(4,3))]:
 for e in (v(1,0),v(F(3,5),F(4,5)),v(F(-5,13),F(12,13))):
  n=J(e)
  for da,db,dc in [(v(3,2),v(1,7),v(-2,3)),(v(0,0),v(-1,6),v(3,0))]:
   lna=mul(1/a,da); lnc=mul(1/c,dc)
   mu=mul(1/c,add(db,mul(-b,lna)))
   qt=mul(F(1,2),add(mu,mul(-1,J(add(lna,lnc)))))
   qf=add(mul(-dot(n,qt)-dot(e,lna),e),mul(dot(n,lna)-dot(e,qt),n))
   S1=mul(a,e); S2=add(mul(b,e),mul(c,n))
   assert dot(da,e)+a*dot(n,qt)==-dot(qf,S1)
   assert -dot(da,n)+a*dot(e,qt)==dot(J(qf),S1)
   assert dot(db,e)+b*dot(n,qt)+dot(dc,n)-c*dot(e,qt)==-dot(qf,S2)
   assert -dot(db,n)+b*dot(e,qt)+dot(dc,e)+c*dot(n,qt)==dot(J(qf),S2)
print('Exact rational verification of the two-frame angle/log-conductivity identities: 12 local jets.')
for s,sign,U in product([F(1,2),F(1),F(3,2)],[-1,1],[F(-1),F(2)]):
 r=s*sign;z=F(3,4);sigma=F(4,3);b=F(1,9)
 vals=[]
 for u in (F(-2,5),F(3,7)):
  du=(U-u)/(z*sigma)
  lhs=r*u+b+z*(sigma/s**2)*r*du
  rhs=(r-r/s**2)*u+b+r*U/s**2
  assert lhs==rhs
  vals.append(lhs)
 assert (vals[0]==vals[1])==(s==1)
print('Robin same-electrode subtraction eliminates every positive scale except unity in exact fixtures.')
print('Arithmetic only; the anchor and stability use analytic PDE arguments.')
