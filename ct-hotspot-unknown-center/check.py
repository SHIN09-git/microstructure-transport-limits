from fractions import Fraction as F
def binom(x,n):
 p=F(1)
 for j in range(n): p*=F(x-j,j+1)
 return p
for n in range(6):
 c=(-1)**n*binom(F(1,2),n)+(F(1,2)*(-1)**(n-1)*binom(F(-1,2),n-1) if n else 0)
 assert c==[1,0,F(1,8),F(1,8),F(15,128),F(7,64)][n]
assert 2*F(1,8)==F(1,4)
p=F(1,2)
assert -p*(p-1)*(p-2)/24+p*p*(p+1)/8==F(1,32)
n=0
for a in (F(3),-F(2,5)):
 for b in (F(1),F(0),F(-5,7)):
  for c1,c2 in ((F(1,5),F(-1,5)),(F(3,7),F(2,9)), (F(0),F(1,4))):
   d=lambda c:b*c/2+a*c*c/8
   e=lambda c:3*b*c*c/8+a*c*c*c/8
   assert e(c1)-e(c2)-F(3,4)*(c1+c2)*(d(c1)-d(c2))==a*(c1-c2)**3/32
   n+=1
print("PASS symmetric lower family and midpoint cubic coefficient")
print(f"PASS {n} exact coefficient recovery identities")
