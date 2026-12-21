from fractions import Fraction as F
from itertools import product
from math import prod
def f(r,m,l):return r*r*(m*r-l)/(r+l)
R=(F(1),F(1,2),F(1,4))
assert [f(r,1,F(1,4)) for r in R[:2]]==[F(3,5), F(1,12)]
assert [F(1,12)+F(31,20)*f(r,1,F(1,2)) for r in R[:2]]==[F(3,5),F(1,12)]
assert [f(r,F(1,4),F(1,4)) for r in R]==[-F(1,216)+F(131,216)*f(r,F(67,131),F(1,2)) for r in R]
assert F(2)*F(1,4)==F(3,4)*F(2,3)
for s,r in product((F(1,10),F(1,17),F(1,29)),R):
 v1=2*f(r,F(1,4),s)
 v2=-F(5,2)*s*s+F(3,4)*f(r,F(2,3),2*s)
 assert v1-v2== -F(5,2)*s**3/(r+s)+10*s**3/(r+2*s)
# Verify the bounded-baseline elimination identity for perfect tip for exact candidate pairs.
S1=sum(R);S2=R[0]*R[1]+R[0]*R[2]+R[1]*R[2];S3=prod(R)
for tau,sig in product((F(1,7),F(1,2),F(8,9)),repeat=2):
 A=(1-tau)*(1-sig);B=tau+sig-2*tau*sig;C=tau*sig
 U=F(7,5); c,cp=F(9,5),F(-1,7)
 p=[C*U,B*U,A*U-C*(c-cp),(c+cp)*(sig-tau),A*(c-cp)]
 q=p[3]+S1*p[4]
 P0=p[0]+S3*q;P1=p[1]+S3*p[4]-S2*q;P2=p[2]-S2*p[4]+S1*q
 E4=P1/S3+S2*P0/S3**2
 E2=P2+S2*P1/S3+(S2**2/S3**2-S1/S3)*P0
 L=A*A+A*(S2*B/S3+C*(S2**2/S3**2-S1/S3))+C*(B/S3+C*S2/S3**2)
 assert L>0 and L*U==A*E2+C*E4
print("PASS exact two-/three-read aliases, perfect-tip elimination, and cubic-contact comparison")
