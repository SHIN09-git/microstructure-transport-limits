from fractions import Fraction as F
from itertools import product
q=F(1,4)
for k in range(1,13):
 x=[q**j for j in range(k)]
 w=[]
 for i in range(k):
  z=F(1)
  for j in range(k):
   if i!=j: z*=-x[j]/(x[i]-x[j])
  w.append(z)
 assert sum(w)==1 and sum(map(abs,w))<=3
 for n in range(1,k): assert sum(y*t**n for y,t in zip(w,x))==0
 product_x=F(1)
 for y in x: product_x*=y
 assert product_x==q**(k*(k-1)//2)
for t in (F(1,7), F(2,5), F(9,10)):
 q0=1-t*t
 c1=t/q0;c2=t/q0**3
 # Substitute p=t+c1*z+c2*z^2 in t*p^2-(1+t^2-z)*p+t; z=a^2.
 assert t-q0*c1==0 and (-q0*c2+c1+t*c1*c1)==0
 assert (4*F(1,16)-1)*c2/3==-c2/4
for t,k in product((F(0),F(1,3),F(1),F(57)),(F(15,17),F(1),F(17,15))):
 beta=-(t-1)/(t+k)
 assert (1+k)*beta**2+(t-1)*(1+beta)**2==(t-1)*(1+k)/(t+k)
print("PASS geometric weights k=1..12, exact moments, noise amplification <= 3")
print("PASS exact shifted-disk fourth-order residual and open-circuit energy algebra")
