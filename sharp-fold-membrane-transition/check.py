from fractions import Fraction as Q
for eps in (Q(1,3),Q(1,7),Q(1,1234)):
 Cplus,Cminus=Q(0),Q(1,2)
 v0,v1=1/(4*eps),-1/(4*eps)
 u_right_center=-Q(1,2)+Cminus+eps*v1
 u_left_center=-Q(1,2)+Cplus-eps*v1
 u_right_zero=Cplus-eps*v0
 u_left_one=-1+Cminus+eps*v0
 assert u_right_center==u_left_center and u_right_zero==u_left_one
 N=(eps.denominator+eps.numerator-1)//eps.numerator
 assert N>=1/eps and N+eps**(-2)/N<=3/eps
print("Exact fold trace continuity, periodicity and balancing: PASS")
for k in range(1,40):
 r=Q(1,2**k)
 len1=r/2; len2=r/4
 assert len1*len2/r**2==Q(1,8)
 assert len1**2/(2*r)**2==Q(1,16)
print("Exact scale-invariant neighboring and opposite ring factors: PASS")
