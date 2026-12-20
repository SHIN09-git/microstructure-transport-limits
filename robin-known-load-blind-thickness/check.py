from fractions import Fraction as F
from math import atan,sqrt
m2=F(1);m3=F(35,32);sums=(F(5,4),F(7,4))
data=[]
for p in sums:
 q=p*(p-m2)/2
 P=[F(2),p]
 for j in range(2,6):P.append(p*P[-1]-q*P[-2])
 assert P[2]/p==m2 and P[3]/p==m3
 assert P[5]/p==3*m2*(m3-m2*m2)*p-m3*m3+2*m2*m2*m3
 d=sqrt(float(p*p-4*q))
 data.append(((float(p)-d)/2,(float(p)+d)/2))
def G(z):
 return sum(atan(x*z) for x in data[0])/sums[0]-sum(atan(x*z) for x in data[1])/sums[1]
assert G(.1)<0<G(100)
print("matched first three terms, differing fifth power sum, and illustrative blind-tail sign change")
print("PASS")
