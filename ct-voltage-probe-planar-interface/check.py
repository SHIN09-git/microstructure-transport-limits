from fractions import Fraction as F
from itertools import product
r=F(1,2);bits=24; b=F(3,4);d=F(5,4);t=r*r
for p,lo,hi in ((F(1,2),F("1.14635"),F("1.14637")),(F(-1,2),F(".82271"),F(".82273"))):
 S=sum((t**n/(1+p*t**n) for n in range(1,bits+1)), F(0))
 tail=t**(bits+1)/((1-t)*(1-abs(p)))
 lower=b*(1+2*(1+p)*S)/d
 upper=lower+2*b*(1+p)*tail/d
 assert lo<lower<upper<hi
for q,m,n in product((F(-1,2),F(1,3),F(0)),(F(-1,4),F(1,2),F(0),F(1)),range(1,7)):
 T=t**n
 B=-2*b*m*T/(1+q*m*T);A=q*B
 D=2*b*(1-m)/(1+q*m*T)
 assert 2*b+A+B/T==D
 assert (1+q)*B==A+B
 assert -(1+q)*B+D*T==2*b*(1+q*m)*T/(1+q*m*T)
print("PASS rational series and rigorous radius-1.25 bias intervals")
print("PASS 72 exact matched modes and product-confounding identities")
